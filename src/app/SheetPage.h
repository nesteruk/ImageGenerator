#pragma once

#include <QWidget>

#include "Workers.h"

class QComboBox;
class QLabel;
class QListWidget;
class QPushButton;
class QSlider;
class QSpinBox;

// A contact sheet: tiles that flow with the window, and the settings for making them.
// There are two kinds: new pictures, and variations of one picture (exploration).
class SheetPage : public QWidget
{
  Q_OBJECT
public:
  explicit SheetPage(std::shared_ptr<const View> original = nullptr, QWidget* parent = nullptr);

  bool explores() const { return original_ != nullptr; }

  int count() const { return (int)tiles_.size(); }
  const Tile& tile(int index) const { return tiles_[index]; }
  int add(const Tile& tile); // returns its index
  void select(int index);
  void generate();

signals:
  void picked(int index);
  void changed(); // there are more or fewer tiles
  void back();    // from an exploration to the picture it came from

protected:
  bool eventFilter(QObject* object, QEvent* event) override;

private:
  void arrange();
  void showProgress();

  const std::shared_ptr<const View> original_; // null for new pictures
  TileMaker maker_;
  std::vector<Tile> tiles_;
  int wanted_ = 0, made_ = 0;

  QSpinBox* number_;
  QComboBox *kind_, *colors_, *style_, *change_, *amount_;
  QPushButton* button_;
  QLabel* progress_;
  QSlider* size_;
  QListWidget* list_;
};
