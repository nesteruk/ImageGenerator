#pragma once

#include <QMainWindow>

#include "ImagePage.h"
#include "SheetPage.h"

class QStackedWidget;

class MainWindow : public QMainWindow
{
  Q_OBJECT
public:
  MainWindow();

private:
  // Exploring a picture puts a sheet of variations on top of the sheet it came from, and so on.
  struct Level
  {
    SheetPage* sheet;
    int index;   // of the picture that is or was open
    Frame frame; // what was shown of it when its exploration began
  };

  SheetPage* sheet() const { return levels_.back().sheet; }
  void addSheet(SheetPage* sheet);
  void leaveSheet(); // back to the picture that was explored
  void open(int index);
  void open(int index, const Frame& frame);

  QStackedWidget* pages_;
  ImagePage* image_;
  std::vector<Level> levels_;
};
