#pragma once

struct ColoringAlgorithm
{
  virtual ~ColoringAlgorithm() {}

  // level: 0..1, spread evenly over the image, so each part of the range covers the same area
  // accent: 0..1, varies slowly over the image and is independent of level
  // the result is linear light, 0..1, so that samples can be averaged
  virtual void Value(float level, float accent, float &r, float &g, float &b) const = 0;

  // changes the colours a little, for a variation of a picture
  virtual void Vary(float amount) = 0;

  // other colours, for exploration; the smallest amounts keep the scheme and change its hues
  virtual void Explore(float amount) = 0;
};
