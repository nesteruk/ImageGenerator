#pragma once

#include <QImage>
#include <QMutex>
#include <QThread>
#include <QWaitCondition>
#include <atomic>
#include <memory>

#include "../stdafx.h"
#include "../Generator.h"

// one picture of the contact sheet
struct Tile
{
  Recipe recipe;
  std::shared_ptr<const Picture> picture;
  Frame frame;  // what the sheet shows of it
  QImage image; // of that frame
};

QString kindTitle(Kind kind);
QString describe(const Recipe& recipe);
// the options of the command line that draw the same thing
QString commandLine(const Recipe& recipe, const Frame& frame);

// Chooses random pictures, one after the other, in the background.
class TileMaker : public QThread
{
  Q_OBJECT
public:
  struct Order
  {
    int count;
    int kind; // of enum Kind, or -1 for a mixture
    Look look;
    // for exploration: count variations of this view, after the view itself
    std::shared_ptr<const View> original = nullptr;
    float amount = 0;
    Change change = Change::Both;
  };

  explicit TileMaker(QObject* parent = nullptr) : QThread(parent) {}
  ~TileMaker() override { stop(); }

  void make(const Order& order); // drops what it was doing
  void stop();
  bool isCurrent(int number) const { return number == run_; }

signals:
  // number tells late tiles of an order that was dropped, see isCurrent
  void made(const Tile& tile, int number);

protected:
  void run() override;

private:
  void makeNew();
  void makeVariations();
  bool deliver(const View& view); // false if the picture cannot be drawn, or the order was dropped

  Order order_ = {};
  vector<vector<float>> seen_; // what the last pictures look like, also those of earlier orders
  int run_ = 0;
  std::atomic<bool> stopped_{ false };
};

// Draws the visible part of a picture in the background: first roughly, then sharp, then smooth.
class ViewRenderer : public QThread
{
  Q_OBJECT
public:
  struct Job
  {
    std::shared_ptr<const Picture> picture;
    Frame frame;
    QSize pixels;
    int number = 0;
  };

  explicit ViewRenderer(QObject* parent = nullptr) : QThread(parent) {}
  ~ViewRenderer() override;

  int request(const std::shared_ptr<const Picture>& picture, const Frame& frame, QSize pixels); // replaces the last request

signals:
  void drawn(const QImage& image, const Frame& frame, int number, bool rough);

protected:
  void run() override;

private:
  QMutex mutex_;
  QWaitCondition wake_;
  Job next_;
  std::atomic<int> latest_{ 0 };
  std::atomic<bool> quit_{ false };
};

Q_DECLARE_METATYPE(Tile)
Q_DECLARE_METATYPE(Frame)
