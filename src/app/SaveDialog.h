#pragma once

#include <QDialog>

#include "ImageView.h"

class QCheckBox;
class QComboBox;
class QLabel;

// Chooses the shape and size of the image to save. The preview shows exactly what will be in it,
// and can be zoomed and moved like the image itself.
class SaveDialog : public QDialog
{
  Q_OBJECT
public:
  SaveDialog(const Tile& tile, const Frame& visible, QWidget* parent);

  QSize pixels() const;
  Frame frame() const; // in the proportions of pixels()

protected:
  void accept() override;

private:
  double ratio() const; // width to height
  void reshape();
  void showPixels();

  const Frame visible_; // in the window
  double shown_ = 0;    // the ratio of the preview
  QComboBox *shape_, *longer_;
  QCheckBox* upright_;
  QLabel* pixels_;
  ImageView* preview_;
};
