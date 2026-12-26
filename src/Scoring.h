#pragma once

// Rates how good a pattern is, whatever kind of pattern it is. Works on a square of levels, 0..1.
struct Scores
{
  float cells;       // how well the patches match themselves a little further on, other than along plain stripes
  float order;       // the same, but stripes count too
  float stripes;     // how close it comes to parallel lines everywhere
  float turning;     // how much the direction differs from patch to patch
  float sizes;       // whether there are shapes of several sizes
  float detail, unevenness, roughness, largestBand;
  float empty;       // the share of patches with hardly anything in them
  float total;
  float flaws;           // of a scene: 0 is none, the worse the lower; see flaws below
  vector<float> look;    // what kind of picture it is, to compare it with others
};

namespace scoring
{
  // averages every 3x3 pixels
  inline vector<float> blur(const vector<float>& from, int size)
  {
    vector<float> image(from.size());
    for (int y = 0; y < size; ++y)
      for (int x = 0; x < size; ++x)
      {
        float sum = 0;
        for (int v = -1; v <= 1; ++v)
          for (int u = -1; u <= 1; ++u)
            sum += from[std::max(0, std::min(size - 1, y + v))*size + std::max(0, std::min(size - 1, x + u))];
        image[y*size + x] = sum / 9;
      }
    return image;
  }

  // half the size
  inline vector<float> shrink(const vector<float>& from, int size)
  {
    const int n = size / 2;
    vector<float> image(n*n);
    for (int y = 0; y < n; ++y)
      for (int x = 0; x < n; ++x)
      {
        const float* p = &from[2*y*size + 2*x];
        image[y*n + x] = (p[0] + p[1] + p[size] + p[size + 1]) / 4;
      }
    return image;
  }

  // how much the image changes at each pixel
  inline vector<float> slopes(const vector<float>& image, int size)
  {
    vector<float> result(size*size, 0.f);
    for (int y = 0; y < size - 1; ++y)
      for (int x = 0; x < size - 1; ++x)
      {
        int k = y*size + x;
        result[k] = hypotf(image[k + 1] - image[k], image[k + size] - image[k]);
      }
    return result;
  }

  // Fine lines, tiny cells and comb-like edges: the share of detail that a slight blur
  // wipes out (a clean edge survives it), at the worst place, so one bad patch counts.
  inline float roughness(const vector<float>& level, const vector<float>& sharp, int size)
  {
    const int window = 24;
    vector<float> soft = slopes(blur(blur(level, size), size), size);
    float worst = 0;
    for (int top = 0; top + window <= size; top += 8)
      for (int left = 0; left + window <= size; left += 8)
      {
        float before = 0, after = 0;
        for (int y = top; y < top + window; ++y)
          for (int x = left; x < left + window; ++x)
          {
            before += sharp[y*size + x];
            after += soft[y*size + x];
          }
        // the constant keeps faint detail in calm areas from counting
        worst = std::max(worst, (before - after) / (before + .02f * window * window));
      }
    return worst;
  }

  // How unevenly the detail is spread: 0 is even. A calm middle with busy edges is the worst,
  // the reverse counts half. Each tile is taken together with the one opposite, so that
  // a steady change from one side of the image to the other doesn't count.
  inline float unevenness(const vector<float>& slope, int size)
  {
    array<float, 16> tile = {};
    for (int y = 0; y < size; ++y)
      for (int x = 0; x < size; ++x)
        tile[y * 4 / size * 4 + x * 4 / size] += std::min(slope[y*size + x], .3f);
    float middle = 0, all = 1e-6f, emptiest = 1e9f, busiest = 0;
    for (int k = 0; k < 16; ++k)
    {
      float pair = tile[k] + tile[15 - k];
      emptiest = std::min(emptiest, pair);
      busiest = std::max(busiest, pair);
      all += tile[k];
      if (k == 5 || k == 6 || k == 9 || k == 10) middle += tile[k];
    }
    float balance = log2f((middle / 4 + 1e-6f) / ((all - middle) / 12 + 1e-6f));
    return std::max(0.f, -balance - .1f) + .5f * std::max(0.f, balance - .15f)
      + std::max(0.f, .6f - emptiest * 8 / all) + std::max(0.f, busiest * 8 / all - 1.6f);
  }

  // what one patch of the image looks like
  struct Patch
  {
    float level, contrast;
    float alongX, alongY; // direction of its lines; as long as they are parallel, at most 1
    float repeat;         // how well it matches itself when shifted, at most 1
    float shift;          // by how much
  };

  inline Patch patch(const vector<float>& image, int size, int left, int top)
  {
    const int n = 32, reach = 14;
    float p[n][n], mean = 0, power = 0, xx = 1e-6f, yy = 1e-6f, xy = 0;
    for (int y = 0; y < n; ++y)
      for (int x = 0; x < n; ++x) mean += p[y][x] = image[(top + y)*size + left + x];
    mean /= n*n;
    for (auto& row : p) for (float& v : row) { v -= mean; power += v*v; }
    for (int y = 0; y < n - 1; ++y)
      for (int x = 0; x < n - 1; ++x)
      {
        float dx = p[y][x + 1] - p[y][x], dy = p[y + 1][x] - p[y][x];
        xx += dx*dx; yy += dy*dy; xy += dx*dy;
      }
    Patch result = { mean, sqrtf(power / (n*n)), (xx - yy) / (xx + yy), 2 * xy / (xx + yy), 0, 0 };
    if (result.contrast < .03f) return result;

    // the best match counts only after a worse one on the way there, or every smooth patch would match
    for (int angle = 0; angle < 16; ++angle)
    {
      float dx = cosf(angle * .19635f), dy = sinf(angle * .19635f), worst = 1;
      int before = 0;
      for (int step = 2; step <= reach; ++step)
      {
        int sx = (int)roundf(dx * step), sy = (int)roundf(dy * step);
        if (sy * 100 + sx == before) continue;
        before = sy * 100 + sx;
        float ab = 0, aa = 1e-6f, bb = 1e-6f;
        for (int y = 0; y < n - sy; y += 2) // half of the rows is enough
          for (int x = std::max(0, -sx); x < std::min(n, n - sx); ++x)
          {
            float a = p[y][x], b = p[y + sy][x + sx];
            ab += a*b; aa += a*a; bb += b*b;
          }
        float match = ab / sqrtf(aa * bb);
        worst = std::min(worst, match);
        float found = std::min(match, match - worst);
        if (found > result.repeat) { result.repeat = found; result.shift = (float)step; }
      }
    }
    return result;
  }
}

inline Scores score(const vector<float>& level, int size)
{
  using namespace scoring;
  Scores s = {};
  vector<float> slope = slopes(level, size);
  s.detail = accumulate(slope.begin(), slope.end(), 0.f) / size;
  s.unevenness = unevenness(slope, size);
  s.roughness = roughness(level, slope, size);
  int area[5] = {};
  for (float l : level) ++area[std::min(4, (int)(l * 5))];
  s.largestBand = (float)*max_element(area, area + 5) / (size*size);

  const vector<float> half = shrink(level, size);
  vector<Patch> patches;
  for (int top = 0; top + 32 <= size / 2; top += 16)
    for (int left = 0; left + 32 <= size / 2; left += 16)
      patches.push_back(patch(half, size / 2, left, top));
  Patch mean = {};
  for (const Patch& p : patches)
  {
    float straight = hypotf(p.alongX, p.alongY);
    s.cells += p.repeat * (1 - straight * straight) / patches.size();
    s.order += std::max(p.repeat, straight) / patches.size();
    s.stripes += straight / patches.size();
    s.empty += (p.contrast < .05f) / (float)patches.size();
    mean.alongX += p.alongX / patches.size();
    mean.alongY += p.alongY / patches.size();
    mean.repeat += p.repeat / patches.size();
    mean.shift += p.shift / patches.size();
  }
  int pairs = 0;
  for (size_t i = 0; i < patches.size(); ++i)
    for (size_t j = 0; j < i; ++j, ++pairs)
    {
      const Patch &a = patches[i], &b = patches[j];
      s.turning += .5f * hypotf(a.alongX - b.alongX, a.alongY - b.alongY);
    }
  s.turning /= pairs;

  // the share of the contrast at each of five sizes
  float share[5], all = 1e-6f;
  vector<float> image = level;
  int n = size;
  for (float& e : share)
  {
    vector<float> soft = blur(blur(image, n), n);
    e = 0;
    for (size_t k = 0; k < image.size(); ++k) e += (image[k] - soft[k]) * (image[k] - soft[k]);
    all += e /= n*n;
    image = shrink(soft, n);
    n /= 2;
  }
  for (float& e : share)
  {
    e /= all;
    if (e > 0) s.sizes -= e * logf(e) / logf(5);
  }

  s.look = {{ mean.alongX, mean.alongY, s.stripes, mean.repeat, .1f * mean.shift, 2 * s.turning, 2*share[0], 2*share[1], 2*share[2], 2*share[3], 2*share[4] }};
  // The weights were fitted to ratings by eye. Every reward has a limit: beyond it a picture
  // is good enough in that respect, so that no single kind of pattern always wins.
  s.total = 2 * std::min(s.cells, .3f) + 2.5f * std::min(s.sizes, .88f) + std::min(s.turning, .2f)
    - 3 * std::max(0.f, s.stripes - .7f) - 2 * std::max(0.f, .6f - s.order)
    - .06f * std::max(0.f, 9 - s.detail) - .05f * std::max(0.f, s.detail - 20)
    - s.unevenness - 2 * std::max(0.f, s.roughness - .35f) - 2 * std::max(0.f, s.largestBand - .35f);
  return s;
}

// What is wrong with a scene. The total above prefers one sort of picture; this only finds the bad ones,
// so that everything else has the same chance. levels: lightness as the eye sees it, 0..1.
inline float flaws(Scores& s, const vector<float>& levels)
{
  float mean = 0, square = 0, dark = 0, light = 0;
  for (float l : levels)
  {
    mean += l;
    square += l*l;
    dark += l < .3f;
    light += l > .93f;
  }
  const float n = (float)levels.size();
  mean /= n;
  const float contrast = sqrtf(std::max(0.f, square / n - mean * mean));
  s.look.push_back(2 * mean);
  s.look.push_back(4 * contrast);
  return -2 * std::max(0.f, s.empty - .1f) - 4 * std::max(0.f, .13f - contrast) - 3 * std::max(0.f, dark / n - .4f) - 2 * std::max(0.f, light / n - .4f)
    - .12f * std::max(0.f, 8 - s.detail) - .05f * std::max(0.f, s.detail - 24)
    - 1.5f * std::max(0.f, s.roughness - .5f) - .4f * std::max(0.f, s.unevenness - .5f) - 2 * std::max(0.f, .56f - s.order)
    - 5 * std::max(0.f, s.stripes - .88f);
}

// How much a picture looks like the ones chosen before it: 1 is the same as one of them.
// strictness: how soon two pictures count as different.
inline float likeness(const vector<float>& look, const vector<vector<float>>& others, float strictness = 4)
{
  float closest = 0, all = 0;
  for (const auto& other : others)
  {
    float distance = 0;
    for (size_t i = 0; i < look.size(); ++i) distance += (look[i] - other[i]) * (look[i] - other[i]);
    float alike = expf(-strictness * distance);
    closest = std::max(closest, alike);
    all += alike;
  }
  return closest + .25f * (all - closest); // the fifth of a kind is worse than the second
}
