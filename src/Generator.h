#pragma once

#include "Picture.h"

// What the command line and the app share: choosing pictures and drawing them.

// all it takes to make the same picture again
struct Recipe
{
  unsigned int seed;
  int depth;
  Look look;
  Kind kind;
  vector<Variation> variations = {};
  int generation = newestGeneration;

  Picture Draw() const { return Picture(seed, depth, look, kind, variations, generation); }
};

// The size of an image of the frame that doesn't stretch it.
inline pair<int, int> pixelsFor(const Frame& frame, int longerSide)
{
  const double w = fabs((double)frame.xmax - frame.xmin), h = fabs((double)frame.ymax - frame.ymin);
  return { std::max(1, (int)lround(longerSide * std::min(1., w / h))), std::max(1, (int)lround(longerSide * std::min(1., h / w))) };
}

// The largest part of the frame, around its middle, that is ratio times as wide as high.
inline Frame crop(const Frame& frame, double ratio)
{
  const double x = ((double)frame.xmin + frame.xmax) / 2, y = ((double)frame.ymin + frame.ymax) / 2;
  const double h = std::min((double)frame.ymax - frame.ymin, ((double)frame.xmax - frame.xmin) / ratio) / 2, w = h * ratio;
  return { (float)(x - w), (float)(x + w), (float)(y - h), (float)(y + h) };
}

inline uint8_t toByte(float linear)
{
  float c = linear <= .0031308f ? 12.92f * linear : 1.055f * powf(linear, 1 / 2.4f) - .055f;
  return (uint8_t)(255 * c + .5f);
}

inline bool never() { return false; }

// Draws the frame as width x height pixels of three bytes. smoothing is the number of samples per
// pixel in each direction. stopped() is asked before every row; when it says yes, the rest stays black.
template <typename Stopped>
vector<uint8_t> render(const Picture& picture, const Frame& frame, int width, int height, int smoothing, Stopped stopped)
{
  vector<uint8_t> image((size_t)width * height * 3);
  const float stepX = (frame.xmax - frame.xmin) / (width * smoothing), stepY = (frame.ymax - frame.ymin) / (height * smoothing);

  // with only one sample, waves have to be coarser to be drawn cleanly
  const float pixel = std::max(stepX, stepY) * std::max(smoothing, 2);

  #pragma omp parallel for schedule(dynamic)
  for (int j = 0; j < height; ++j)
  {
    if (stopped()) continue;
    for (int i = 0; i < width; ++i)
    {
      float sum[3] = {};
      for (int v = 0; v < smoothing; ++v)
      {
        for (int u = 0; u < smoothing; ++u)
        {
          float r, g, b;
          picture.Color(frame.xmin + (i * smoothing + u + .5f) * stepX, frame.ymin + (j * smoothing + v + .5f) * stepY, r, g, b, pixel);
          sum[0] += r;
          sum[1] += g;
          sum[2] += b;
        }
      }
      size_t k = ((size_t)j * width + i) * 3;
      for (int c = 0; c < 3; ++c)
        image[k + c] = toByte(sum[c] / (smoothing * smoothing));
    }
  }
  return image;
}

inline vector<uint8_t> render(const Picture& picture, const Frame& frame, int width, int height, int smoothing)
{
  return render(picture, frame, width, height, smoothing, never);
}

// How many pictures to choose one from. The older formulas of generation 3 are seldom bad, and take longer.
inline int usualCandidates(Kind kind, int generation) { return generation < 2 ? 128 : generation > 2 && kind == Kind::Older ? 20 : 32; }

inline Kind mixedKind(random_device& rd, int generation = newestGeneration)
{
  if (generation > 1) return (Kind)(rd() % (2 * kindCount - 1) / 2); // weaves are much alike, so there are half as many
  return (Kind)(rd() % (firstKindCount + 1) % firstKindCount); // waves are twice as likely as each of the others
}

// How much a candidate deserves to be chosen. For a scene the score only leaves out the bad ones;
// among the good ones it is chance, and that it differs from the pictures before.
inline float worth(const Scores& score, const vector<vector<float>>& chosen, int generation, float luck)
{
  if (generation < 2) return score.total - likeness(score.look, chosen);
  return 3 * std::min(0.f, score.flaws + .1f) + .4f * luck - 1.5f * likeness(score.look, chosen, 1.2f);
}

// Draws small versions of several random pictures and returns the seed of the best one.
// Those that look like the pictures chosen before get less, so that a batch is varied.
template <typename Stopped>
unsigned int chooseSeed(random_device& rd, int candidates, const Recipe& recipe, const Frame& frame, vector<vector<float>>& chosen, Stopped stopped)
{
  vector<unsigned int> seeds(candidates);
  vector<float> luck(candidates);
  for (auto& s : seeds) s = rd();
  for (auto& l : luck) l = rd() / 4294967296.f;
  vector<float> scores(candidates, -numeric_limits<float>::infinity());
  vector<vector<float>> looks(candidates);

  #pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < candidates; ++i)
  {
    if (stopped()) continue;
    Picture picture(seeds[i], recipe.depth, recipe.look, recipe.kind, {}, recipe.generation);
    if (!picture.Valid()) continue;
    const Scores score = picture.Score(frame);
    looks[i] = score.look;
    scores[i] = worth(score, chosen, recipe.generation, luck[i]);
  }
  const size_t best = max_element(scores.begin(), scores.end()) - scores.begin();
  if (!looks[best].empty()) chosen.push_back(looks[best]);
  if (recipe.generation > 1 && chosen.size() > 48) chosen.erase(chosen.begin()); // long enough ago
  return seeds[best];
}

inline unsigned int chooseSeed(random_device& rd, int candidates, const Recipe& recipe, const Frame& frame, vector<vector<float>>& chosen)
{
  return chooseSeed(rd, candidates, recipe, frame, chosen, never);
}

// a part of a picture
struct View
{
  Recipe recipe;
  Frame frame;
};

// Exploration: the same view of a picture much like the given one, with other shapes, other colours
// or both. It is the best of several, so that the variations are good ones and differ from the
// original and from those chosen before. If none can be drawn, it is the original.
template <typename Stopped>
View chooseVariation(random_device& rd, int candidates, const View& original, float amount, Change change, vector<vector<float>>& chosen, Stopped stopped)
{
  if (chosen.empty()) chosen.push_back(original.recipe.Draw().Score(original.frame).look);
  vector<View> views(candidates, original);
  for (View& view : views) view.recipe.variations.push_back({ rd(), amount, change });
  vector<float> scores(candidates, -numeric_limits<float>::infinity());
  vector<vector<float>> looks(candidates);

  #pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < candidates; ++i)
  {
    if (stopped()) continue;
    const Picture picture = views[i].recipe.Draw();
    if (!picture.Valid()) continue;
    const Scores score = picture.Score(views[i].frame);
    looks[i] = score.look;
    scores[i] = views[i].recipe.generation > 1 ? 3 * std::min(0.f, score.flaws + .1f) - likeness(score.look, chosen)
      : score.total - .5f * likeness(score.look, chosen);
  }
  const size_t best = max_element(scores.begin(), scores.end()) - scores.begin();
  if (looks[best].empty()) return original;
  chosen.push_back(looks[best]);
  return views[best];
}
