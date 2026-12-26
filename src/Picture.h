#pragma once

#include "Random.h"
#include "RandomFunction.hpp"
#include "SheetPattern.h"
#include "Equalizer.h"
#include "Scene.h"
#include "PaletteColoring.h"
#include "Scoring.h"

// Which version of the generator a seed belongs to. The first draws one pattern all over the image and
// is kept so that its seeds still give the same pictures; the second makes scenes, see Scene.h; the third
// is the same with other older formulas, see Vocabulary.h, and calms what is finer than a pixel.
const int newestGeneration = 3;

// What a variation changes. Slight is how variations were at first: small changes of the numbers and
// the hues together. It is kept for the pictures that were saved with it.
enum class Change { Slight, Shapes, Colors, Both };
const int changeCount = 4;
const char* const changeNames[changeCount] = { "slight", "shapes", "colors", "both" };

// A change to a picture. Several, one after the other, lead away from it step by step.
struct Variation
{
  unsigned int seed;
  float amount; // 0 (nothing) to about 1
  Change change;

  Variation(unsigned int seed, float amount, Change change = Change::Slight) : seed(seed), amount(amount), change(change) {}
};

// Everything a seed stands for: the formula, the warp and the colours.
class Picture
{
  // a slow wave in each direction bends the image without shredding it
  struct Parameters
  {
    float warp, warpX[3], warpY[3];
    float evenness;
    float accentX, accentY, accentPhase;
  } p;
  // one of these three
  RandomFunction::Part formula;        // of Kind::Waves
  unique_ptr<sheets::Pattern> pattern; // of the other kinds
  unique_ptr<Scene> scene;             // since generation 2
  unique_ptr<ColoringAlgorithm> coloring;
  Equalizer levels;
  vector<float> homeSample;
  bool valid = false;
  int generation;

  // calls value(x, y) with the bent coordinates
  template <typename Function> float Bent(float x, float y, Function value) const
  {
    return value(x + p.warp * sinf(p.warpX[0] * x + p.warpX[1] * y + p.warpX[2]),
                 y + p.warp * sinf(p.warpY[0] * x + p.warpY[1] * y + p.warpY[2]));
  }

  float Value(float x, float y) const
  {
    return Bent(x, y, [this](float u, float v) { return pattern ? pattern->Value(u, v) : formula->Eval(u, v); });
  }

  float Tone(float value) const { return pattern ? pattern->Tone(levels, value) : levels(value, p.evenness); }

  template <typename Function> static vector<float> Sample(const Frame& frame, Function value)
  {
    vector<float> sample(sampleSize * sampleSize);
    for (int j = 0; j < sampleSize; ++j)
      for (int i = 0; i < sampleSize; ++i)
        sample[j*sampleSize + i] = value(frame.xmin + (frame.xmax - frame.xmin) * (i + .5f) / sampleSize,
                                         frame.ymin + (frame.ymax - frame.ymin) * (j + .5f) / sampleSize);
    return sample;
  }

  vector<float> Sample(const Frame& frame) const { return Sample(frame, [this](float x, float y) { return Value(x, y); }); }

  void MakeWaves(int depth)
  {
    RandomFunction::Maker maker;
    Layout& layout = maker.layout;
    const float turns[] = { 1.5708f, 1.0472f, .7854f, randrange(.4f, 1.5f) };
    float turn = turns[randint(4)];
    layout.direction[0] = randint(3) ? randrange(0, 3.1416f) : 0;
    layout.direction[1] = layout.direction[0] + turn;
    layout.direction[2] = layout.direction[0] - turn;
    for (int i = 0; i < 2; ++i)
    {
      float reach = i || randint(2) ? 10.f : 4.f; // rings around a centre outside the image are arcs
      layout.centreX[i] = reach * randfloat2();
      layout.centreY[i] = reach * randfloat2();
    }
    int most = std::max(1, depth - 2); // simple formulas give the clearest order, so they are more common
    formula = maker.Wave(std::min(depth, 2) + std::min(randint(most), randint(most)), 2.5f * powf(3.2f, randfloat()));

    p.warp = randint(5) < 2 ? randrange(.3f, 1.f) : 0.f;
    for (int i = 0; i < 2; ++i)
    {
      p.warpX[i] = .5f * randfloat2();
      p.warpY[i] = .5f * randfloat2();
    }
    p.warpX[2] = randrange(0, 6.2832f);
    p.warpY[2] = randrange(0, 6.2832f);
    p.evenness = randrange(.3f, 1);
    p.accentX = .4f * randfloat2();
    p.accentY = .4f * randfloat2();
    p.accentPhase = randrange(0, 6.2832f);
  }

  void MakePattern(sheets::Kind kind, int depth)
  {
    pattern.reset(new sheets::Pattern(kind, depth));
    p.warp = pattern->warp;
    copy(pattern->warpX, pattern->warpX + 3, p.warpX);
    copy(pattern->warpY, pattern->warpY + 3, p.warpY);
    p.evenness = 1;
    p.accentX = pattern->accentX;
    p.accentY = pattern->accentY;
    p.accentPhase = pattern->accentPhase;
  }

  void Explore(const Variation& variation, int depth)
  {
    const float amount = variation.amount;
    rng().seed(variation.seed);
    if (variation.change != Change::Colors)
    {
      if (scene) scene->Explore(amount);
      else
      {
        VaryFormula(std::min(.7f, 1.5f * amount));
        // small: seldom, medium: one time out of two, large: always
        for (int i = 0; i < 2; ++i)
          if (chance(i ? .5f * amount : 2 * amount))
          {
            if (pattern) pattern->Regrow(depth);
            else RandomFunction::Regrow(formula);
          }
      }
      if (variation.change == Change::Both && randint(4) == 0) return; // some keep their colours
    }
    if (variation.change == Change::Shapes) return;
    p.accentPhase += drift(3);
    coloring->Explore(amount);
  }

  void MakeScene(Kind kind, int depth, int generation)
  {
    scene.reset(new Scene(kind, depth, generation));
    p = {}; // a scene has its own ways to bend
    p.accentX = .4f * randfloat2();
    p.accentY = .4f * randfloat2();
    p.accentPhase = randrange(0, 6.2832f);
  }

  void Vary(const Variation& variation)
  {
    const float amount = variation.amount;
    rng().seed(variation.seed);
    if (scene)
    {
      scene->Vary(amount);
      p.accentPhase += drift(3 * amount);
      coloring->Vary(amount);
      return;
    }
    VaryFormula(amount);
    p.accentPhase += drift(3 * amount);
    coloring->Vary(amount);
  }

  // the shapes of generation 1
  void VaryFormula(float amount)
  {
    if (pattern) pattern->Vary(amount);
    else
    {
      RandomFunction::Changes changes;
      formula->Vary(amount, changes);
    }
    p.warp = p.warp > 0 ? p.warp * stretch(amount) : chance(.3f * amount) ? randrange(.2f, .7f) : 0;
    for (int i = 0; i < 3; ++i)
    {
      p.warpX[i] += drift((i < 2 ? .2f : 2.f) * amount);
      p.warpY[i] += drift((i < 2 ? .2f : 2.f) * amount);
    }
    if (!pattern) p.evenness = std::max(.2f, std::min(1.f, p.evenness + drift(.5f * amount)));
  }

  // returns false if the formula cannot be drawn
  bool FitPattern()
  {
    return pattern->Fit(Sample(home, [this](float x, float y)
    {
      return Bent(x, y, [this](float u, float v) { return pattern->Shape(u, v); });
    }));
  }

  // A scene is judged by how light its colours are, as the eye would see it.
  Scores ScoreScene(const Frame& frame) const
  {
    float sum[3] = {};
    const vector<float> sample = Sample(frame, [&](float x, float y)
    {
      float c[3];
      Color(x, y, c[0], c[1], c[2]);
      for (int i = 0; i < 3; ++i) sum[i] += c[i];
      return cbrtf(.2126f * c[0] + .7152f * c[1] + .0722f * c[2]);
    });
    for (float s : sample)
      if (!std::isfinite(s))
      {
        Scores none = {};
        none.total = none.flaws = -100;
        return none;
      }
    Scores result = score(sample, sampleSize);
    result.flaws = flaws(result, sample);
    const float all = sum[0] + sum[1] + sum[2] + 1e-6f;
    for (float s : sum) result.look.push_back(1.5f * s / all);
    scene->Describe(result.look);
    return result;
  }

public:
  static const int sampleSize = 192; // the grid used for scoring and for fitting the colours

  Picture(unsigned int seed, int depth, const Look& look, Kind kind = Kind::Waves, const vector<Variation>& variations = {}, int generation = newestGeneration) : generation(generation)
  {
    rng().seed(seed);
    if (generation > 1)
    {
      MakeScene(kind, depth, generation);
      coloring.reset(new PaletteColoring(look, true));
      for (const Variation& v : variations) v.change == Change::Slight ? Vary(v) : Explore(v, depth);
      if (!variations.empty()) scene->Fit();
      valid = scene->Valid();
      return;
    }
    if (kind == Kind::Waves) MakeWaves(depth);
    else MakePattern((sheets::Kind)((int)kind - 1), depth);
    coloring.reset(new PaletteColoring(look));
    for (const Variation& v : variations) v.change == Change::Slight ? Vary(v) : Explore(v, depth);
    if (pattern && !FitPattern()) return;
    // always fitted to the same frame, so that another one shows another part of the same picture
    homeSample = Sample(home);
    valid = levels.Fit(homeSample);
  }

  bool Valid() const { return valid; }

  string Formula() const
  {
    ostringstream os;
    if (scene) scene->Print(os);
    else if (pattern) pattern->Print(os);
    else os << *formula;
    return os.str();
  }

  // The colour of a point is linear light. pixel: the size of the pixels, so that what is finer can be
  // left out; without it, and in the first two generations, everything is drawn.
  void Color(float x, float y, float& r, float& g, float& b, float pixel = 0) const
  {
    float accent = .5f + .5f * sinf(p.accentX * x + p.accentY * y + p.accentPhase);
    if (scene) scene->Color(*coloring, accent, x, y, generation > 2 ? pixel : 0, r, g, b);
    else coloring->Value(Tone(Value(x, y)), accent, r, g, b);
  }

  Scores Score(const Frame& frame) const
  {
    if (scene) return ScoreScene(frame);
    const bool same = frame.xmin == home.xmin && frame.xmax == home.xmax && frame.ymin == home.ymin && frame.ymax == home.ymax;
    vector<float> sample = same ? homeSample : Sample(frame);
    for (float& s : sample) s = Tone(s);
    Scores result = score(sample, sampleSize);

    // the look includes the average colour and what the formula is made of
    float sum[3] = {};
    for (float y = .05f; y < 1; y += .1f)
      for (float x = .05f; x < 1; x += .1f)
      {
        float c[3];
        Color(frame.xmin + (frame.xmax - frame.xmin) * x, frame.ymin + (frame.ymax - frame.ymin) * y, c[0], c[1], c[2]);
        for (int i = 0; i < 3; ++i) sum[i] += c[i];
      }
    float all = sum[0] + sum[1] + sum[2] + 1e-6f;
    for (float s : sum) result.look.push_back(s / all);
    for (auto type : { RandomFunction::Rings, RandomFunction::Spokes, RandomFunction::Contours, RandomFunction::Blend, RandomFunction::Echo, RandomFunction::Fold })
      result.look.push_back(formula && formula->Has(type) ? .6f : 0);
    result.look.push_back(pattern ? 1.f : 0);
    return result;
  }
};
