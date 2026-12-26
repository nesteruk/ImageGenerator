#pragma once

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

  // evenness 1 gives every colour the same area, 0 keeps the shape of the waves
  float operator()(float value, float evenness) const
  {
    if (!(value > values.front())) value = values.front();
    if (value > values.back()) value = values.back();
    size_t i = std::min<size_t>(values.size() - 1, upper_bound(values.begin(), values.end(), value) - values.begin());
    float t = (value - values[i - 1]) / (values[i] - values[i - 1]);
    float even = ranks[i - 1] + (ranks[i] - ranks[i - 1]) * t;
    float plain = (value - values.front()) / (values.back() - values.front());
    return plain + (even - plain) * evenness;
  }
};
