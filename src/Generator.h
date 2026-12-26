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

  Picture Draw() const { return Picture(seed, depth, look, kind); }
};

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
          picture.Color(frame.xmin + (i * smoothing + u + .5f) * stepX, frame.ymin + (j * smoothing + v + .5f) * stepY, r, g, b);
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

// one of all the kinds; the newest is twice as likely as each of the others
inline Kind mixedKind(random_device& rd) { return (Kind)(rd() % (kindCount + 1) % kindCount); }

// Draws small versions of several random pictures and returns the seed of the best one.
// Those that look like the pictures chosen before get less, so that a batch is varied.
template <typename Stopped>
unsigned int chooseSeed(random_device& rd, int candidates, const Recipe& recipe, const Frame& frame, vector<vector<float>>& chosen, Stopped stopped)
{
  vector<unsigned int> seeds(candidates);
  for (auto& s : seeds) s = rd();
  vector<float> scores(candidates, -numeric_limits<float>::infinity());
  vector<vector<float>> looks(candidates);

  #pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < candidates; ++i)
  {
    if (stopped()) continue;
    Picture picture(seeds[i], recipe.depth, recipe.look, recipe.kind);
    if (!picture.Valid()) continue;
    const Scores score = picture.Score(frame);
    looks[i] = score.look;
    scores[i] = score.total - likeness(score.look, chosen);
  }
  const size_t best = max_element(scores.begin(), scores.end()) - scores.begin();
  if (!looks[best].empty()) chosen.push_back(looks[best]);
  return seeds[best];
}

inline unsigned int chooseSeed(random_device& rd, int candidates, const Recipe& recipe, const Frame& frame, vector<vector<float>>& chosen)
{
  return chooseSeed(rd, candidates, recipe, frame, chosen, never);
}
