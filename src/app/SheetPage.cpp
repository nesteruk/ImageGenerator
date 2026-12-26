#include <QComboBox>
#include <QEvent>
#include <QHBoxLayout>
#include <QKeyEvent>
#include <QLabel>
#include <QListWidget>
#include <QPainter>
#include <QPushButton>
#include <QScrollBar>
#include <QSettings>
#include <QSlider>
#include <QSpinBox>
#include <QStyledItemDelegate>
#include <QVBoxLayout>

#include "SheetPage.h"

namespace
{
  const int gap = 10;

  // draws only the picture, as large as its cell allows
  class TileDelegate : public QStyledItemDelegate
  {
  public:
    using QStyledItemDelegate::QStyledItemDelegate;

    void paint(QPainter* painter, const QStyleOptionViewItem& option, const QModelIndex& index) const override
    {
      const int side = std::min(option.rect.width(), option.rect.height()) - gap;
      QRect square(0, 0, side, side);
      square.moveCenter(option.rect.center());
      painter->save();
      painter->setRenderHint(QPainter::SmoothPixmapTransform);
      painter->drawPixmap(square, index.data(Qt::DecorationRole).value<QPixmap>());
      if (option.state & (QStyle::State_Selected | QStyle::State_MouseOver))
      {
        painter->setPen(QPen(option.palette.color(QPalette::Highlight), option.state & QStyle::State_Selected ? 4 : 2));
        painter->drawRect(square);
      }
      painter->restore();
    }
  };
}

SheetPage::SheetPage(std::shared_ptr<const View> original, QWidget* parent) : QWidget(parent), original_(original)
{
  number_ = new QSpinBox;
  number_->setRange(1, 300);
  number_->setValue(24);

  kind_ = new QComboBox;
  kind_->addItem("Mixed", -1);
  for (int i = 0; i < kindCount; ++i) kind_->addItem(kindTitle((Kind)i), i);

  colors_ = new QComboBox;
  colors_->addItem("Varied", -1);
  colors_->addItem("One", 1);
  colors_->addItem("Two", 2);
  colors_->addItem("Three", 3);
  colors_->addItem("Many", 0);

  style_ = new QComboBox;
  style_->addItem("Smooth", true);
  style_->addItem("Flat", false);

  change_ = new QComboBox;
  change_->addItem("Shapes and colours", (int)Change::Both);
  change_->addItem("Only shapes", (int)Change::Shapes);
  change_->addItem("Only colours", (int)Change::Colors);

  amount_ = new QComboBox;
  amount_->addItem("Small", .1f);
  amount_->addItem("Medium", .25f);
  amount_->addItem("Large", .6f);
  amount_->setCurrentIndex(1);
  if (explores()) // as in the last exploration
  {
    const QSettings settings;
    change_->setCurrentIndex(std::max(0, change_->findData(settings.value("explore/change"))));
    amount_->setCurrentIndex(std::max(0, std::min(2, settings.value("explore/amount", 1).toInt())));
    connect(change_, &QComboBox::activated, this, [this] { QSettings().setValue("explore/change", change_->currentData()); });
    connect(amount_, &QComboBox::activated, this, [](int index) { QSettings().setValue("explore/amount", index); });
  }

  button_ = new QPushButton;
  button_->setShortcut(QKeySequence("Ctrl+G"));
  progress_ = new QLabel;
  size_ = new QSlider(Qt::Horizontal);
  size_->setRange(120, 480);
  size_->setValue(220);
  size_->setFixedWidth(130);
  size_->setToolTip("Size of the images on the sheet");

  auto* bar = new QHBoxLayout;
  const auto field = [bar](const QString& name, QWidget* widget)
  {
    auto* label = new QLabel(name);
    label->setBuddy(widget);
    bar->addWidget(label);
    bar->addWidget(widget);
    bar->addSpacing(8);
  };
  if (explores())
  {
    auto* back = new QPushButton("‹ Back to image");
    back->setToolTip("Leave these variations (Esc)");
    connect(back, &QPushButton::clicked, this, &SheetPage::back);
    bar->addWidget(back);
    bar->addSpacing(8);
  }
  field(explores() ? "Variations" : "Images", number_);
  for (QComboBox* box : { kind_, colors_, style_, change_, amount_ })
    if ((box == change_ || box == amount_) == explores())
      field(box == kind_ ? "Pattern" : box == colors_ ? "Colours" : box == style_ ? "Style" : box == change_ ? "Vary" : "Changes", box);
    else
    {
      box->setParent(this);
      box->hide();
    }
  bar->addWidget(button_);
  bar->addWidget(progress_);
  bar->addStretch();
  field("Size", size_);

  list_ = new QListWidget;
  list_->setViewMode(QListView::IconMode);
  list_->setMovement(QListView::Static);
  list_->setResizeMode(QListView::Adjust);
  list_->setUniformItemSizes(true);
  list_->setMouseTracking(true);
  list_->setFrameShape(QFrame::NoFrame);
  list_->setVerticalScrollMode(QAbstractItemView::ScrollPerPixel);
  list_->setVerticalScrollBarPolicy(Qt::ScrollBarAlwaysOn); // or the tiles would jump when it comes and goes
  list_->setItemDelegate(new TileDelegate(list_));
  list_->viewport()->installEventFilter(this);
  list_->installEventFilter(this);

  setFocusProxy(list_);

  auto* layout = new QVBoxLayout(this);
  layout->addLayout(bar);
  layout->addWidget(list_, 1);

  connect(button_, &QPushButton::clicked, this, [this]
  {
    if (maker_.isRunning() && made_ < wanted_)
    {
      maker_.stop();
      wanted_ = made_;
      showProgress();
    }
    else generate();
  });
  connect(size_, &QSlider::valueChanged, this, &SheetPage::arrange);
  connect(list_, &QListWidget::itemClicked, this, [this](QListWidgetItem* item) { emit picked(list_->row(item)); });
  connect(&maker_, &TileMaker::made, this, [this](const Tile& tile, int number)
  {
    if (!maker_.isCurrent(number) || made_ >= wanted_) return; // of an order that was stopped
    ++made_;
    add(tile);
    showProgress();
  });
  showProgress();
}

void SheetPage::generate()
{
  maker_.stop();
  tiles_.clear();
  list_->clear();
  made_ = 0;
  wanted_ = number_->value() + (explores() ? 1 : 0); // the original comes first, to compare with
  maker_.make({ number_->value(), kind_->currentData().toInt(), { style_->currentData().toBool(), -1, colors_->currentData().toInt() },
    original_, amount_->currentData().toFloat(), (Change)change_->currentData().toInt() });
  showProgress();
  emit changed();
}

int SheetPage::add(const Tile& tile)
{
  tiles_.push_back(tile);
  auto* item = new QListWidgetItem;
  item->setData(Qt::DecorationRole, QPixmap::fromImage(tile.image));
  item->setToolTip(explores() && count() == 1 ? "The original" : describe(tile.recipe));
  item->setSizeHint(list_->gridSize());
  list_->addItem(item);
  emit changed();
  return count() - 1;
}

void SheetPage::select(int index)
{
  list_->setCurrentRow(index);
  list_->scrollToItem(list_->item(index));
  list_->setFocus();
}

void SheetPage::showProgress()
{
  const bool busy = made_ < wanted_;
  button_->setText(busy ? "Stop" : "Generate");
  progress_->setText(busy ? QString("%1 of %2").arg(made_).arg(wanted_) : QString());
}

// makes the tiles a little larger or smaller than asked, so that every row fills the width
void SheetPage::arrange()
{
  // the width in which the list itself arranges its items; one tile too wide and it would leave a column empty
  const int width = list_->maximumViewportSize().width() - 2 * style()->pixelMetric(QStyle::PM_DefaultFrameWidth, nullptr, list_) - 1;
  const int columns = std::max(1, (width + size_->value() / 2) / (size_->value() + gap));
  const int cell = std::max(gap + 1, width / columns);
  if (list_->gridSize() == QSize(cell, cell)) return;
  list_->setGridSize({ cell, cell });
  for (int i = 0; i < list_->count(); ++i) list_->item(i)->setSizeHint({ cell, cell });
}

bool SheetPage::eventFilter(QObject* object, QEvent* event)
{
  if (event->type() == QEvent::Resize) arrange();
  if (object == list_ && event->type() == QEvent::KeyPress && explores() && static_cast<QKeyEvent*>(event)->key() == Qt::Key_Escape)
  {
    emit back();
    return true;
  }
  if (object == list_ && event->type() == QEvent::KeyPress && list_->currentRow() >= 0)
  {
    const int key = static_cast<QKeyEvent*>(event)->key(); // on the Mac the list itself ignores Return
    if (key == Qt::Key_Return || key == Qt::Key_Enter)
    {
      emit picked(list_->currentRow());
      return true;
    }
  }
  return QWidget::eventFilter(object, event);
}
