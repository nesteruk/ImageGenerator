#include <QApplication>

#include "MainWindow.h"

int main(int argc, char* argv[])
{
  QApplication app(argc, argv);
  app.setApplicationName("Image Generator");
  app.setOrganizationName("ImageGenerator");
  MainWindow window;
  window.show();
  return app.exec();
}
