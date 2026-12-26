#pragma once

#include <QPointF>
#include <QWidget>

#include "Workers.h"

// Shows any part of a picture. Zooming and panning draw the formula again, so it is always sharp.
class ImageView : public QWidget
{
  Q_OBJECT
public:
  explicit ImageView(QWidget* parent = nullptr);

  void show(const Tile& tile, const Frame& frame); // frame is where to start
  void reset();                                // as on the contact sheet
  void zoom(double factor, QPointF around);    // in widget coordinates; the point stays where it is
  void zoom(double factor) { zoom(factor, rect().center()); }
  double magnification() const;                // 1 is the whole image
  Frame frame() const;
  void look(const Frame& frame);               // all of it is visible, in the middle

signals:
  void moved();

protected:
  void paintEvent(QPaintEvent*) override;
  void resizeEvent(QResizeEvent* event) override;
  void wheelEvent(QWheelEvent* event) override;
  void mousePressEvent(QMouseEvent* event) override;
  void mouseMoveEvent(QMouseEvent* event) override;
  void mouseReleaseEvent(QMouseEvent* event) override;
  void mouseDoubleClickEvent(QMouseEvent* event) override;
  void keyPressEvent(QKeyEvent* event) override;
  bool event(QEvent* event) override;

private:
  struct Drawing { QImage image; Frame frame; int number = 0; };

  void pan(QPointF pixels);
  void update();

  std::shared_ptr<const Picture> picture_;
  Frame whole_ = home;      // what the contact sheet shows
  QPointF centre_;          // in the coordinates of the formula
  double span_ = 12;        // what the shorter side of the view covers
  Drawing rough_, sharp_;
  int first_ = 0;           // number of the first request for this picture
  QPointF grabbed_;
  ViewRenderer renderer_;
};
