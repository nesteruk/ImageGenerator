#include "Workers.h"

namespace
{
  const int candidates = 128;  // to choose each picture from
  const int variationCandidates = 16; // enough to leave out the failures; more would only drift away
  const int tilePixels = 480;

  // leaves some of the cores to the rest of the app
  void useCores(int spare)
  {
#ifdef _OPENMP
    omp_set_num_threads(std::max(1, omp_get_num_procs() - spare));
#else
    (void)spare;
#endif
  }

  template <typename Stopped>
  QImage draw(const Picture& picture, const Frame& frame, QSize size, int smoothing, Stopped stopped)
  {
    const auto bytes = render(picture, frame, size.width(), size.height(), smoothing, stopped);
    return QImage(bytes.data(), size.width(), size.height(), 3 * (qsizetype)size.width(), QImage::Format_RGB888)
      .convertToFormat(QImage::Format_RGB32);
  }
}

QString kindTitle(Kind kind)
{
  static const char* const titles[kindCount] = { "Waves", "Mirrored tiles", "Kaleidoscope", "Spirals and rays", "Older formulas", "Grids" };
  return titles[(int)kind];
}

QString describe(const Recipe& recipe)
{
  QString text = QString("%1, seed %2").arg(kindTitle(recipe.kind)).arg(recipe.seed);
  if (!recipe.variations.empty()) text += ", varied";
  return text;
}

QString commandLine(const Recipe& recipe, const Frame& frame)
{
  QString line = QString("--kind %1 --d %2 --s %3 --style %4").arg(kindNames[(int)recipe.kind]).arg(recipe.depth)
    .arg(recipe.seed).arg(recipe.look.smooth ? "smooth" : "flat");
  if (recipe.look.colors >= 0) line += " --colors " + (recipe.look.colors ? QString::number(recipe.look.colors) : QString("many"));
  if (recipe.look.vividness >= 0) line += " --vivid " + QString::number(recipe.look.vividness, 'g', 9);
  if (!recipe.variations.empty()) line += " --vary";
  for (const Variation& v : recipe.variations) line += " " + QString::number(v.seed) + " " + QString::number(v.amount, 'g', 9);
  line += " --f";
  for (float edge : { frame.xmin, frame.xmax, frame.ymin, frame.ymax }) line += " " + QString::number(edge, 'g', 9);
  return line;
}

void TileMaker::make(const Order& order)
{
  stop();
  order_ = order;
  ++run_;
  stopped_ = false;
  start();
}

void TileMaker::stop()
{
  stopped_ = true;
  wait();
}

void TileMaker::run()
{
  useCores(2);
  if (order_.original) makeVariations();
  else makeNew();
}

bool TileMaker::deliver(const View& view)
{
  auto picture = std::make_shared<const Picture>(view.recipe.Draw());
  if (stopped_ || !picture->Valid()) return false;
  const QImage image = draw(*picture, view.frame, { tilePixels, tilePixels }, 2, [this] { return stopped_.load(); });
  if (stopped_) return false;
  emit made({ view.recipe, picture, view.frame, image }, run_);
  return true;
}

void TileMaker::makeNew()
{
  random_device rd;
  vector<vector<float>> chosen; // what the pictures so far look like
  for (int made = 0; made < order_.count && !stopped_;)
  {
    Recipe recipe = { 0, 6, order_.look, order_.kind < 0 ? mixedKind(rd) : (Kind)order_.kind };
    // simpler formulas suit these kinds too; the contact sheets used the same depths
    if (recipe.kind == Kind::Spirals) recipe.depth = 4;
    else if (recipe.kind != Kind::Waves) recipe.depth = 4 + rd() % 3;
    recipe.seed = chooseSeed(rd, candidates, recipe, home, chosen, [this] { return stopped_.load(); });
    if (stopped_) return;
    if (deliver({ recipe, home })) ++made;
  }
}

void TileMaker::makeVariations()
{
  random_device rd;
  vector<vector<float>> chosen;
  deliver(*order_.original);
  for (int made = 0; made < order_.count && !stopped_;)
  {
    const View view = chooseVariation(rd, variationCandidates, *order_.original, order_.amount, chosen, [this] { return stopped_.load(); });
    if (stopped_) return;
    if (deliver(view)) ++made;
  }
}

ViewRenderer::~ViewRenderer()
{
  {
    QMutexLocker lock(&mutex_);
    quit_ = true;
    ++latest_;
    wake_.wakeAll();
  }
  wait();
}

int ViewRenderer::request(const std::shared_ptr<const Picture>& picture, const Frame& frame, QSize pixels)
{
  QMutexLocker lock(&mutex_);
  next_ = { picture, frame, pixels, ++latest_ };
  if (!isRunning()) start();
  wake_.wakeAll();
  return next_.number;
}

void ViewRenderer::run()
{
  useCores(1);
  int done = 0;
  for (;;)
  {
    Job job;
    {
      QMutexLocker lock(&mutex_);
      while (!quit_ && next_.number == done) wake_.wait(&mutex_);
      if (quit_) return;
      job = next_;
      done = job.number;
    }
    const auto outdated = [&] { return latest_ != job.number; };
    // the rough one is always finished, so that something new shows up even while the view keeps moving
    const QSize rough(std::max(1, job.pixels.width() / 4), std::max(1, job.pixels.height() / 4));
    emit drawn(draw(*job.picture, job.frame, rough, 1, never), job.frame, job.number, true);
    for (int smoothing : { 1, 3 })
    {
      const QImage image = draw(*job.picture, job.frame, job.pixels, smoothing, outdated);
      if (outdated()) break;
      emit drawn(image, job.frame, job.number, false);
    }
  }
}
