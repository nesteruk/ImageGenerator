#include <QStackedWidget>

#include "MainWindow.h"

MainWindow::MainWindow()
{
  setWindowTitle("Image Generator");
  image_ = new ImagePage;
  pages_ = new QStackedWidget;
  pages_->addWidget(image_);
  setCentralWidget(pages_);
  resize(1200, 860);

  connect(image_, &ImagePage::back, this, [this]
  {
    pages_->setCurrentWidget(sheet());
    sheet()->select(levels_.back().index);
  });
  connect(image_, &ImagePage::step, this, [this](int by) { open(levels_.back().index + by); });
  connect(image_, &ImagePage::made, this, [this](const Tile& tile)
  {
    const int index = levels_.front().sheet->add(tile);
    if (levels_.size() == 1 && pages_->currentWidget() == image_) open(index);
  });
  connect(image_, &ImagePage::explore, this, [this](const View& view)
  {
    levels_.back().frame = view.frame;
    addSheet(new SheetPage(std::make_shared<const View>(view)));
  });
  addSheet(new SheetPage);
}

void MainWindow::addSheet(SheetPage* sheet)
{
  levels_.push_back({ sheet, 0, home });
  pages_->addWidget(sheet);
  pages_->setCurrentWidget(sheet);
  sheet->setFocus();
  connect(sheet, &SheetPage::picked, this, [this](int index) { open(index); });
  connect(sheet, &SheetPage::back, this, &MainWindow::leaveSheet);
  connect(sheet, &SheetPage::changed, this, [this, sheet]
  {
    // the sheet may still be growing while one of its pictures is open
    if (sheet == this->sheet() && pages_->currentWidget() == image_) image_->setPlace(levels_.back().index, sheet->count());
  });
  sheet->generate();
}

void MainWindow::leaveSheet()
{
  if (levels_.size() < 2) return;
  SheetPage* left = sheet();
  levels_.pop_back();
  open(levels_.back().index, levels_.back().frame);
  pages_->removeWidget(left);
  left->deleteLater();
}

void MainWindow::open(int index)
{
  if (index >= 0 && index < sheet()->count()) open(index, sheet()->tile(index).frame);
}

void MainWindow::open(int index, const Frame& frame)
{
  levels_.back().index = index;
  pages_->setCurrentWidget(image_);
  image_->show(sheet()->tile(index), frame, index, sheet()->count(), sheet()->explores());
}
