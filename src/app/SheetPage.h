#pragma once

#include <QWidget>

#include "Workers.h"

class QComboBox;
class QLabel;
class QListWidget;
class QPushButton;
class QSlider;
class QSpinBox;

// The contact sheet: tiles that flow with the window, and the settings for making them.
class SheetPage : public QWidget
{
  Q_OBJECT
public:
  explicit SheetPage(QWidget* parent = nullptr);

  int count() const { return (int)tiles_.size(); }
  const Tile& tile(int index) const { return tiles_[index]; }
  int add(const Tile& tile); // returns its index
  void select(int index);
  void generate();

signals:
  void picked(int index);
  void changed(); // there are more or fewer tiles

protected:
  bool eventFilter(QObject* object, QEvent* event) override;

private:
  void arrange();
  void showProgress();

  TileMaker maker_;
  std::vector<Tile> tiles_;
  int wanted_ = 0, made_ = 0;

  QSpinBox* number_;
  QComboBox *kind_, *colors_, *style_;
  QPushButton* button_;
  QLabel* progress_;
  QSlider* size_;
  QListWidget* list_;
};
