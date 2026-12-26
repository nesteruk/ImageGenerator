#include <QCheckBox>
#include <QComboBox>
#include <QDialogButtonBox>
#include <QFormLayout>
#include <QHBoxLayout>
#include <QLabel>
#include <QPushButton>
#include <QSettings>
#include <QVBoxLayout>

#include "SaveDialog.h"

namespace
{
  const int previewSide = 460;
}

SaveDialog::SaveDialog(const Tile& tile, const Frame& visible, QWidget* parent) : QDialog(parent), visible_(visible)
{
  setWindowTitle("Save image");
  shape_ = new QComboBox;
  shape_->addItem("As in the window", QSize());
  for (const QSize& s : { QSize(1, 1), QSize(5, 4), QSize(4, 3), QSize(3, 2), QSize(16, 10), QSize(16, 9), QSize(21, 9) })
    shape_->addItem(QString("%1:%2").arg(s.width()).arg(s.height()), s);
  upright_ = new QCheckBox("Portrait");
  longer_ = new QComboBox;
  for (int pixels : { 1024, 1920, 2048, 3840, 4096, 8192 }) longer_->addItem(QString("%1 pixels").arg(pixels), pixels);
  pixels_ = new QLabel;
  preview_ = new ImageView;
  preview_->setToolTip("Drag and zoom to choose what is in the image");

  QSettings settings;
  shape_->setCurrentIndex(std::max(0, shape_->findText(settings.value("saveRatio").toString())));
  upright_->setChecked(settings.value("savePortrait", false).toBool());
  longer_->setCurrentIndex(std::max(0, longer_->findData(settings.value("saveLongerSide", 4096))));

  auto* shapes = new QHBoxLayout;
  shapes->addWidget(shape_);
  shapes->addWidget(upright_);
  shapes->addStretch();
  auto* sizes = new QHBoxLayout;
  sizes->addWidget(longer_);
  sizes->addWidget(pixels_);
  sizes->addStretch();
  auto* form = new QFormLayout;
  form->addRow("Shape", shapes);
  form->addRow("Longer side", sizes);

  auto* frame = new QWidget; // keeps its size, so that the window doesn't jump with every shape
  frame->setFixedSize(previewSide, previewSide);
  auto* middle = new QVBoxLayout(frame);
  middle->setContentsMargins(0, 0, 0, 0);
  middle->addWidget(preview_, 0, Qt::AlignCenter);

  auto* buttons = new QDialogButtonBox(QDialogButtonBox::Save | QDialogButtonBox::Cancel);
  buttons->button(QDialogButtonBox::Save)->setText("Save…"); // the file comes next
  auto* layout = new QVBoxLayout(this);
  layout->addWidget(frame, 0, Qt::AlignCenter);
  layout->addLayout(form);
  layout->addWidget(buttons);

  connect(buttons, &QDialogButtonBox::accepted, this, &SaveDialog::accept);
  connect(buttons, &QDialogButtonBox::rejected, this, &QDialog::reject);
  connect(shape_, &QComboBox::currentIndexChanged, this, &SaveDialog::reshape);
  connect(upright_, &QCheckBox::toggled, this, &SaveDialog::reshape);
  connect(longer_, &QComboBox::currentIndexChanged, this, &SaveDialog::showPixels);
  preview_->show(tile, visible);
  reshape();
}

double SaveDialog::ratio() const
{
  const QSize s = shape_->currentData().toSize();
  if (s.isEmpty()) return ((double)visible_.xmax - visible_.xmin) / ((double)visible_.ymax - visible_.ymin);
  return upright_->isChecked() ? (double)s.height() / s.width() : (double)s.width() / s.height();
}

void SaveDialog::reshape()
{
  const QSize s = shape_->currentData().toSize();
  upright_->setEnabled(!s.isEmpty() && s.width() != s.height());

  // as much as fits in what the window shows; what was moved or zoomed here before stays so
  Frame next = crop(visible_, ratio());
  if (shown_ > 0)
  {
    const Frame now = preview_->frame(), start = crop(visible_, shown_);
    const double zoom = ((double)now.xmax - now.xmin) / ((double)start.xmax - start.xmin);
    const double x = ((double)now.xmin + now.xmax) / 2, y = ((double)now.ymin + now.ymax) / 2;
    const double w = ((double)next.xmax - next.xmin) / 2 * zoom, h = ((double)next.ymax - next.ymin) / 2 * zoom;
    next = { (float)(x - w), (float)(x + w), (float)(y - h), (float)(y + h) };
  }
  shown_ = ratio();
  preview_->setFixedSize(qRound(previewSide * std::min(1., shown_)), qRound(previewSide * std::min(1., 1 / shown_)));
  preview_->look(next);
  showPixels();
}

QSize SaveDialog::pixels() const
{
  const int longer = longer_->currentData().toInt();
  return { std::max(1, qRound(longer * std::min(1., ratio()))), std::max(1, qRound(longer * std::min(1., 1 / ratio()))) };
}

Frame SaveDialog::frame() const
{
  // the preview is rounded to its own pixels, the image to others
  const QSize size = pixels();
  return crop(preview_->frame(), (double)size.width() / size.height());
}

void SaveDialog::showPixels()
{
  const QSize size = pixels();
  pixels_->setText(QString("%1 × %2").arg(size.width()).arg(size.height()));
}

void SaveDialog::accept()
{
  QSettings settings;
  settings.setValue("saveRatio", shape_->currentText());
  settings.setValue("savePortrait", upright_->isChecked());
  settings.setValue("saveLongerSide", longer_->currentData());
  QDialog::accept();
}
