#pragma once

#include "Random.h"
#include "RandomFunction.hpp"
#include "Coloring.h"

struct Frame { float xmin, xmax, ymin, ymax; };

// Maps the values of a function to 0..1 so that every part of 0..1 covers the
// same area of the image. This is what spreads the colours evenly.
class Equalizer
{
  vector<float> values, ranks;
public:
  // returns false if the function cannot be drawn: it is constant, infinite or not a number
  bool Fit(vector<float> samples)
  {
    for (float s : samples)
      if (!std::isfinite(s)) return false;
    sort(samples.begin(), samples.end());

    values.clear();
    ranks.clear();
    const size_t n = samples.size(), step = std::max<size_t>(1, n / 1024);
    for (size_t i = 0; i < n; i += step)
    {
      // equal values share the middle of the range they take up
      auto same = equal_range(samples.begin(), samples.end(), samples[i]);
      if (!values.empty() && values.back() == samples[i]) continue;
      values.push_back(samples[i]);
      ranks.push_back(.5f * ((same.first - samples.begin()) + (same.second - samples.begin())) / n);
    }
    return values.size() > 1;
  }

  float operator()(float value) const
  {
    if (!(value > values.front())) return ranks.front();
    if (value >= values.back()) return ranks.back();
    size_t i = upper_bound(values.begin(), values.end(), value) - values.begin();
    float t = (value - values[i - 1]) / (values[i] - values[i - 1]);
    return ranks[i - 1] + (ranks[i] - ranks[i - 1]) * t;
  }
};

// Everything a seed stands for: the formulas, the warp and the colours.
class Picture
{
  static const int inputs = 4;       // x, y, distance from a centre, diagonal
  static const int sampleSize = 128; // the grid used for scoring and for fitting the colours

  Frame frame;
  unique_ptr<RandomFunction> shape;
  unique_ptr<ColoringAlgorithm> coloring;
  Equalizer levels;
  float centreX, centreY;
  float warp, warpX[3], warpY[3];
  float accentX, accentY, accentPhase;
  bool valid;

  float Shape(float u, float v) const
  {
    float x = frame.xmin + (frame.xmax - frame.xmin) * u;
    float y = frame.ymin + (frame.ymax - frame.ymin) * v;
    // one slow wave in each direction bends the image without shredding it
    float wx = x + warp * sinf(warpX[0] * x + warpX[1] * y + warpX[2]);
    float wy = y + warp * sinf(warpY[0] * x + warpY[1] * y + warpY[2]);
    const float params[inputs] = { wx, wy, hypotf(wx - centreX, wy - centreY), (wx + wy) * .7071f };
    return shape->Eval(params);
  }

public:
  Picture(unsigned int seed, int depth, const Frame& frame) : frame(frame)
  {
    rng().seed(seed);
    shape.reset(new RandomFunction(inputs, depth));
    centreX = randrange(frame.xmin, frame.xmax);
    centreY = randrange(frame.ymin, frame.ymax);
    warp = randint(2) ? randrange(.3f, 1.f) : 0.f;
    for (int i = 0; i < 2; ++i)
    {
      warpX[i] = .5f * randfloat2();
      warpY[i] = .5f * randfloat2();
    }
    warpX[2] = randrange(0, 6.2832f);
    warpY[2] = randrange(0, 6.2832f);
    accentX = 5 * randfloat2();
    accentY = 5 * randfloat2();
    accentPhase = randrange(0, 6.2832f);
    coloring.reset(new PaletteColoring());
    valid = levels.Fit(Sample());
  }

  bool Valid() const { return valid; }
  const RandomFunction& Formula() const { return *shape; }

  // u and v run from 0 to 1 across the image; the colour is linear light
  void Color(float u, float v, float& r, float& g, float& b) const
  {
    float accent = .5f + .5f * sinf(accentX * u + accentY * v + accentPhase);
    coloring->Value(levels(Shape(u, v)), accent, r, g, b);
  }

  vector<float> Sample() const
  {
    vector<float> result(sampleSize * sampleSize);
    for (int j = 0; j < sampleSize; ++j)
      for (int i = 0; i < sampleSize; ++i)
        result[j*sampleSize + i] = Shape((i + .5f) / sampleSize, (j + .5f) / sampleSize);
    return result;
  }

  struct Scores { float elements, specks, repetition, largestBand, total; };
  Scores Score() const;
};

namespace scoring
{
  // How strongly the image repeats itself: 0 is not at all, 1 is a perfect pattern.
  // Looks for the shift, other than none, at which the image best matches itself.
  inline float repetition(const vector<float>& level, int size)
  {
    const int n = 64, maxShift = 32, scale = size / n;
    vector<float> small(n*n, 0.f);
    double mean = 0, power = 0;
    for (int j = 0; j < size; ++j)
      for (int i = 0; i < size; ++i)
        small[(j / scale)*n + i / scale] += level[j*size + i] / (scale*scale);
    for (float s : small) mean += s / (n*n);
    for (float& s : small) { s -= mean; power += s*s / (n*n); }
    if (power < 1e-6) return 1;

    const int w = 2 * maxShift + 1;
    vector<float> match(w * (maxShift + 1), -1.f);
    for (int dy = 0; dy <= maxShift; ++dy)
      for (int dx = -maxShift; dx <= maxShift; ++dx)
      {
        float sum = 0;
        int x0 = std::max(0, -dx), x1 = std::min(n, n - dx);
        for (int y = 0; y < n - dy; ++y)
          for (int x = x0; x < x1; ++x)
            sum += small[y*n + x] * small[(y + dy)*n + x + dx];
        match[dy*w + dx + maxShift] = sum / ((x1 - x0) * (n - dy)) / power;
      }

    float best = 0;
    for (int dy = 0; dy < maxShift; ++dy)
      for (int dx = -maxShift + 1; dx < maxShift; ++dx)
      {
        if (dx*dx + dy*dy < 16) continue;
        float here = match[dy*w + dx + maxShift];
        bool peak = true;
        for (int v = -1; v <= 1 && peak; ++v)
          for (int u = -1; u <= 1 && peak; ++u)
            if (dy + v >= 0 && match[(dy + v)*w + dx + u + maxShift] > here + 1e-4f) peak = false;
        if (peak) best = std::max(best, here);
      }
    return best;
  }
}

// Rates how well the picture reads, from the 128x128 sample:
// - elements: share of the image taken up by separate, compact shapes of a visible size
// - specks: share taken up by shapes too small to see, i.e. noise
// - repetition: see above
// - largestBand: share of the most common colour (a fifth is ideal)
inline Picture::Scores Picture::Score() const
{
  const int n = sampleSize, total = n*n;
  vector<float> level = Sample();
  vector<int> band(total), stack;
  int bandArea[paletteStops] = {};
  for (int k = 0; k < total; ++k)
  {
    level[k] = levels(level[k]);
    band[k] = std::min(paletteStops - 1, (int)(level[k] * paletteStops));
    ++bandArea[band[k]];
  }

  float elements = 0, specks = 0;
  vector<bool> seen(total, false);
  for (int start = 0; start < total; ++start)
  {
    if (seen[start]) continue;
    int area = 0, edges = 0;
    seen[start] = true;
    stack.assign(1, start);
    while (!stack.empty())
    {
      int k = stack.back();
      stack.pop_back();
      ++area;
      int x = k % n, y = k / n;
      const int next[] = { x > 0 ? k - 1 : -1, x < n - 1 ? k + 1 : -1, y > 0 ? k - n : -1, y < n - 1 ? k + n : -1 };
      for (int m : next)
      {
        if (m < 0) continue;
        if (band[m] != band[start]) ++edges;
        else if (!seen[m]) { seen[m] = true; stack.push_back(m); }
      }
    }
    float share = (float)area / total;
    float compact = edges ? std::min(1.f, 25.f * area / ((float)edges*edges)) : 0.f; // a square has 16 areas per squared edge
    if (area < 12) specks += share;
    else if (share > .002f && share < .08f) elements += share * sqrtf(compact);
  }

  Scores s;
  s.elements = elements;
  s.specks = specks;
  s.repetition = scoring::repetition(level, n);
  s.largestBand = (float)*max_element(bandArea, bandArea + paletteStops) / total;
  s.total = s.elements - 3 * s.specks
    - 1.5f * std::max(0.f, s.repetition - .6f)
    - 2 * std::max(0.f, s.largestBand - .3f);
  return s;
}
