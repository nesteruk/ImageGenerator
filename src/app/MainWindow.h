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
  void open(int index);

  QStackedWidget* pages_;
  SheetPage* sheet_;
  ImagePage* image_;
  int index_ = 0; // of the picture that is open
};
