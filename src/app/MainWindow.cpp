#include <QStackedWidget>

#include "MainWindow.h"

MainWindow::MainWindow()
{
  setWindowTitle("Image Generator");
  sheet_ = new SheetPage;
  image_ = new ImagePage;
  pages_ = new QStackedWidget;
  pages_->addWidget(sheet_);
  pages_->addWidget(image_);
  setCentralWidget(pages_);
  resize(1200, 860);

  connect(sheet_, &SheetPage::picked, this, &MainWindow::open);
  connect(sheet_, &SheetPage::changed, this, [this]
  {
    if (pages_->currentWidget() == image_) image_->setPlace(index_, sheet_->count()); // the sheet may still be growing
  });
  connect(image_, &ImagePage::back, this, [this]
  {
    pages_->setCurrentWidget(sheet_);
    sheet_->select(index_);
  });
  connect(image_, &ImagePage::step, this, [this](int by) { open(index_ + by); });
  connect(image_, &ImagePage::made, this, [this](const Tile& tile)
  {
    const int index = sheet_->add(tile);
    if (pages_->currentWidget() == image_) open(index);
  });
  sheet_->generate();
}

void MainWindow::open(int index)
{
  if (index < 0 || index >= sheet_->count()) return;
  index_ = index;
  pages_->setCurrentWidget(image_);
  image_->show(sheet_->tile(index), index, sheet_->count());
}
