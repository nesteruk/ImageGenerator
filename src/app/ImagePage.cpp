#include <QComboBox>
#include <QDialog>
#include <QDialogButtonBox>
#include <QDir>
#include <QFileDialog>
#include <QFormLayout>
#include <QHBoxLayout>
#include <QKeyEvent>
#include <QLabel>
#include <QMessageBox>
#include <QProgressDialog>
#include <QPushButton>
#include <QSaveFile>
#include <QSettings>
#include <QShortcut>
#include <QStandardPaths>
#include <QTimer>
#include <QVBoxLayout>

#include "ImagePage.h"

ImagePage::ImagePage(QWidget* parent) : QWidget(parent)
{
  auto* bar = new QHBoxLayout;
  const auto button = [this, bar](const QString& text, const QString& tip, const QKeySequence& key, auto action)
  {
    auto* b = new QPushButton(text);
    b->setFocusPolicy(Qt::NoFocus); // the keys belong to the image
    b->setToolTip(key.isEmpty() ? tip : tip + " (" + key.toString(QKeySequence::NativeText) + ")");
    b->setShortcut(key);
    connect(b, &QPushButton::clicked, this, action);
    bar->addWidget(b);
    return b;
  };
  button("‹ Contact sheet", "Back to the contact sheet (Esc)", {}, [this] { emit back(); });
  bar->addSpacing(12);
  previous_ = button("‹", "Previous image of the sheet", QKeySequence("Ctrl+["), [this] { emit step(-1); });
  next_ = button("›", "Next image of the sheet", QKeySequence("Ctrl+]"), [this] { emit step(1); });
  another_ = button("New image", "Make another image with the same pattern and colour settings; it is added to the sheet", QKeySequence("Ctrl+N"), [this] { another(); });
  bar->addSpacing(12);
  button("−", "Zoom out", QKeySequence("Ctrl+-"), [this] { view_->zoom(1 / 1.5); });
  button("+", "Zoom in", QKeySequence("Ctrl+="), [this] { view_->zoom(1.5); });
  button("Whole image", "Reset zoom and position", QKeySequence("Ctrl+0"), [this] { view_->reset(); });
  bar->addSpacing(12);
  save_ = button("Save…", "Save what is shown, at any size", QKeySequence::Save, [this] { save(); });
  bar->addStretch();
  state_ = new QLabel;
  state_->setTextInteractionFlags(Qt::TextSelectableByMouse);
  bar->addWidget(state_);

  view_ = new ImageView;
  auto* layout = new QVBoxLayout(this);
  layout->addLayout(bar);
  layout->addWidget(view_, 1);

  connect(view_, &ImageView::moved, this, &ImagePage::showState);
  connect(&maker_, &TileMaker::made, this, [this](const Tile& tile, int number)
  {
    if (!maker_.isCurrent(number)) return;
    another_->setEnabled(true);
    emit made(tile);
  });
}

ImagePage::~ImagePage()
{
  if (!saving_) return;
  *cancelled_ = true;
  saving_->wait();
}

void ImagePage::show(const Tile& tile, int index, int count)
{
  maker_.stop(); // a new image must not replace the one just picked
  another_->setEnabled(true);
  tile_ = tile;
  setPlace(index, count);
  view_->show(tile);
  view_->setFocus();
}

void ImagePage::keyPressEvent(QKeyEvent* event)
{
  if (event->key() == Qt::Key_Escape) emit back();
  else QWidget::keyPressEvent(event);
}

void ImagePage::setPlace(int index, int count)
{
  previous_->setEnabled(index > 0);
  next_->setEnabled(index + 1 < count);
}

void ImagePage::showState()
{
  state_->setText(QString("%1   %2×").arg(describe(tile_.recipe)).arg(view_->magnification(), 0, 'g', 3));
}

void ImagePage::another()
{
  another_->setEnabled(false);
  maker_.make({ 1, (int)tile_.recipe.kind, tile_.recipe.look });
}

void ImagePage::save()
{
  if (saving_) return;
  QDialog dialog(this);
  dialog.setWindowTitle("Save image");
  auto* shape = new QComboBox;
  shape->addItem("As in the window");
  shape->addItem("Square, from the middle");
  auto* size = new QComboBox;
  for (int pixels : { 1024, 2048, 4096, 8192 }) size->addItem(QString("%1 pixels").arg(pixels), pixels);
  QSettings settings;
  shape->setCurrentIndex(settings.value("saveShape", 0).toInt());
  size->setCurrentIndex(settings.value("saveSize", 2).toInt());
  auto* buttons = new QDialogButtonBox(QDialogButtonBox::Save | QDialogButtonBox::Cancel);
  connect(buttons, &QDialogButtonBox::accepted, &dialog, &QDialog::accept);
  connect(buttons, &QDialogButtonBox::rejected, &dialog, &QDialog::reject);
  auto* form = new QFormLayout(&dialog);
  form->addRow("Shape", shape);
  form->addRow("Longer side", size);
  form->addRow(buttons);
  if (dialog.exec() != QDialog::Accepted) return;
  settings.setValue("saveShape", shape->currentIndex());
  settings.setValue("saveSize", size->currentIndex());

  const Frame frame = shape->currentIndex() ? view_->square() : view_->frame();
  const double longer = size->currentData().toInt(), w = frame.xmax - frame.xmin, h = frame.ymax - frame.ymin;
  const QSize pixels(std::max(1, qRound(longer * std::min(1., w / h))), std::max(1, qRound(longer * std::min(1., h / w))));

  const QString folder = settings.value("saveFolder", QStandardPaths::writableLocation(QStandardPaths::PicturesLocation)).toString();
  const QString file = QFileDialog::getSaveFileName(this, "Save image",
    QDir(folder).filePath(QString("%1-%2.png").arg(kindNames[(int)tile_.recipe.kind]).arg(tile_.recipe.seed)), "PNG images (*.png)");
  if (file.isEmpty()) return;
  settings.setValue("saveFolder", QFileInfo(file).path());
  write(file, frame, pixels);
}

void ImagePage::write(const QString& file, const Frame& frame, QSize size)
{
  auto cancelled = cancelled_ = std::make_shared<std::atomic<bool>>(false);
  auto rows = std::make_shared<std::atomic<int>>(0);
  auto error = std::make_shared<QString>();
  const auto picture = tile_.picture;
  const QString recipe = commandLine(tile_.recipe, frame);

  auto* progress = new QProgressDialog("Drawing the image…", "Cancel", 0, size.height(), this);
  progress->setWindowModality(Qt::WindowModal);
  progress->setAutoClose(false);
  progress->setAutoReset(false);
  progress->setMinimumDuration(500);
  connect(progress, &QProgressDialog::canceled, this, [cancelled] { *cancelled = true; });
  auto* timer = new QTimer(progress);
  connect(timer, &QTimer::timeout, progress, [progress, rows, cancelled] { if (!*cancelled) progress->setValue(*rows); });
  timer->start(100);

  save_->setEnabled(false);
  saving_ = QThread::create([picture, frame, size, file, recipe, cancelled, rows, error]
  {
    const auto bytes = ::render(*picture, frame, size.width(), size.height(), 3, [&] { ++*rows; return cancelled->load(); });
    if (*cancelled) return;
    QImage image(bytes.data(), size.width(), size.height(), 3 * (qsizetype)size.width(), QImage::Format_RGB888);
    image.setText("ImageGenerator", recipe); // enough to draw it again
    QSaveFile out(file);
    if (!out.open(QIODevice::WriteOnly) || !image.save(&out, "PNG") || !out.commit()) *error = out.errorString();
  });
  connect(saving_, &QThread::finished, this, [=, this]
  {
    saving_->deleteLater();
    saving_ = nullptr;
    save_->setEnabled(true);
    progress->deleteLater();
    if (!error->isEmpty()) QMessageBox::warning(this, "Save image", "The image could not be saved: " + *error);
  });
  saving_->start();
}
