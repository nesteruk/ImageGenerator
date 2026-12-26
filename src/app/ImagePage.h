#pragma once

#include <QWidget>

#include "ImageView.h"

class QLabel;
class QPushButton;

// Work on one picture: zoom, pan, move through the sheet, make another one, save.
class ImagePage : public QWidget
{
  Q_OBJECT
public:
  explicit ImagePage(QWidget* parent = nullptr);
  ~ImagePage() override;

  // variation: the picture is on a sheet of variations, where new ones don't belong
  void show(const Tile& tile, const Frame& frame, int index, int count, bool variation);
  void setPlace(int index, int count); // on the contact sheet

signals:
  void back();
  void step(int by); // to another picture of the sheet
  void made(const Tile& tile);
  void explore(const View& view);

protected:
  void keyPressEvent(QKeyEvent* event) override;

private:
  void another();
  void save();
  void write(const QString& file, const Frame& frame, QSize size);
  void showState();

  Tile tile_;
  TileMaker maker_;
  QThread* saving_ = nullptr;
  std::shared_ptr<std::atomic<bool>> cancelled_;

  ImageView* view_;
  QPushButton *previous_, *next_, *another_, *save_;
  QLabel* state_;
};
