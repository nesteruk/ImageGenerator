#include <QKeyEvent>
#include <QMouseEvent>
#include <QNativeGestureEvent>
#include <QPainter>
#include <QWheelEvent>

#include "ImageView.h"

namespace
{
  const double homeSpan = home.xmax - home.xmin;
  // beyond these there is nothing to see: float coordinates run out of digits, or the detail turns to noise
  const double smallestSpan = homeSpan / 100, largestSpan = homeSpan * 10, farthest = homeSpan * 10;
}

ImageView::ImageView(QWidget* parent) : QWidget(parent)
{
  setFocusPolicy(Qt::StrongFocus);
  setCursor(Qt::OpenHandCursor);
  setMinimumSize(200, 200);
  connect(&renderer_, &ViewRenderer::drawn, this, [this](const QImage& image, const Frame& frame, int number, bool rough)
  {
    if (number < first_) return; // another picture
    (rough ? rough_ : sharp_) = { image, frame, number };
    QWidget::update();
  });
}

void ImageView::show(const Tile& tile, const Frame& frame)
{
  picture_ = tile.picture;
  rough_ = {};
  whole_ = tile.frame;
  sharp_ = { tile.image, whole_, 0 }; // until the first drawing is ready
  first_ = 0;
  look(frame);
}

void ImageView::reset() { look(whole_); }

void ImageView::look(const Frame& frame)
{
  centre_ = { ((double)frame.xmin + frame.xmax) / 2, ((double)frame.ymin + frame.ymax) / 2 };
  const double w = (double)frame.xmax - frame.xmin, h = (double)frame.ymax - frame.ymin;
  span_ = std::max(w / std::max(1, width()), h / std::max(1, height())) * std::min(width(), height());
  update();
}

double ImageView::magnification() const { return homeSpan / span_; }

Frame ImageView::frame() const
{
  const double unit = span_ / std::max(1, std::min(width(), height())) / 2;
  const double w = width() * unit, h = height() * unit;
  return { (float)(centre_.x() - w), (float)(centre_.x() + w), (float)(centre_.y() - h), (float)(centre_.y() + h) };
}

void ImageView::update()
{
  if (!picture_) return;
  const int number = renderer_.request(picture_, frame(), size() * devicePixelRatioF());
  if (!first_) first_ = number;
  QWidget::update();
  emit moved();
}

void ImageView::zoom(double factor, QPointF around)
{
  const double span = std::max(smallestSpan, std::min(largestSpan, span_ / factor));
  const QPointF fromCentre = (around - QRectF(rect()).center()) / std::min(width(), height());
  centre_ += fromCentre * (span_ - span);
  span_ = span;
  pan({});
}

void ImageView::pan(QPointF pixels)
{
  centre_ -= pixels * (span_ / std::min(width(), height()));
  centre_.setX(std::max(-farthest, std::min(farthest, centre_.x())));
  centre_.setY(std::max(-farthest, std::min(farthest, centre_.y())));
  update();
}

void ImageView::paintEvent(QPaintEvent*)
{
  QPainter painter(this);
  painter.fillRect(rect(), QColor(32, 32, 32));
  painter.setRenderHint(QPainter::SmoothPixmapTransform);
  const Frame now = frame();
  const auto place = [&](const Drawing& drawing)
  {
    if (drawing.image.isNull()) return;
    const double x = width() / ((double)now.xmax - now.xmin), y = height() / ((double)now.ymax - now.ymin);
    painter.drawImage(QRectF(QPointF((drawing.frame.xmin - now.xmin) * x, (drawing.frame.ymin - now.ymin) * y),
                             QPointF((drawing.frame.xmax - now.xmin) * x, (drawing.frame.ymax - now.ymin) * y)), drawing.image);
  };
  // the last sharp drawing covers what it can until the next one is ready, unless it is enlarged too much
  const bool enlarged = (sharp_.frame.ymax - sharp_.frame.ymin) > 4 * (now.ymax - now.ymin);
  if (sharp_.number < rough_.number) place(rough_);
  if (sharp_.number >= rough_.number || !enlarged) place(sharp_);
}

void ImageView::resizeEvent(QResizeEvent*) { update(); }

void ImageView::wheelEvent(QWheelEvent* event)
{
  // two fingers on a trackpad move the image, a wheel zooms, and so does either with Cmd
  const bool trackpad = event->phase() != Qt::NoScrollPhase && !event->pixelDelta().isNull();
  if (trackpad && !(event->modifiers() & Qt::ControlModifier)) pan(event->pixelDelta());
  else zoom(pow(1.0015, event->angleDelta().y()), event->position());
  event->accept();
}

bool ImageView::event(QEvent* event)
{
  if (event->type() == QEvent::NativeGesture)
  {
    auto* gesture = static_cast<QNativeGestureEvent*>(event);
    if (gesture->gestureType() == Qt::ZoomNativeGesture)
    {
      zoom(std::max(.2, 1 + gesture->value()), gesture->position());
      return true;
    }
  }
  return QWidget::event(event);
}

void ImageView::mousePressEvent(QMouseEvent* event)
{
  if (event->button() != Qt::LeftButton) return;
  grabbed_ = event->position();
  setCursor(Qt::ClosedHandCursor);
}

void ImageView::mouseMoveEvent(QMouseEvent* event)
{
  if (!(event->buttons() & Qt::LeftButton)) return;
  pan(event->position() - grabbed_);
  grabbed_ = event->position();
}

void ImageView::mouseReleaseEvent(QMouseEvent*) { setCursor(Qt::OpenHandCursor); }

void ImageView::mouseDoubleClickEvent(QMouseEvent* event)
{
  if (event->button() == Qt::LeftButton) zoom(2, event->position());
}

void ImageView::keyPressEvent(QKeyEvent* event)
{
  const double step = std::min(width(), height()) / 8.;
  switch (event->key())
  {
  case Qt::Key_Left: pan({ step, 0 }); break;
  case Qt::Key_Right: pan({ -step, 0 }); break;
  case Qt::Key_Up: pan({ 0, step }); break;
  case Qt::Key_Down: pan({ 0, -step }); break;
  case Qt::Key_Plus: case Qt::Key_Equal: zoom(1.25); break;
  case Qt::Key_Minus: zoom(.8); break;
  case Qt::Key_0: reset(); break;
  default: QWidget::keyPressEvent(event);
  }
}
