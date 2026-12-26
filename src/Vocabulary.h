#pragma once

#include "Fields.h"
#include "SmoothFunctions.h"

// The older formulas of generation 3. Every picture first draws its own small vocabulary, a few functions
// of the many in SmoothFunctions.h, some of them favourites, and then builds a random tree of nothing else.
// So two pictures don't only differ in their numbers, they speak different languages.
namespace smooth
{
  // Maps values to 0..1 like Equalizer, but as a curve without corners. Values beyond those it was fitted
  // to come closer and closer to 0 and 1, so nothing is cut off when the view moves on or zooms out.
  class Levels
  {
    static const int bins = 192;
    float first = 0, width = 1;       // of a bin
    array<float, bins + 1> level, slope; // at the borders of the bins; in between the slope is linear
  public:
    // evenness: 1 gives every tone the same area, 0 keeps the values as they are
    bool Fit(vector<float> sample, float evenness)
    {
      for (float s : sample)
        if (!std::isfinite(s)) return false;
      sort(sample.begin(), sample.end());
      const size_t n = sample.size(), tail = n / 100;
      first = sample[tail];
      const float range = sample[n - 1 - tail] - first;
      if (!(range > 1e-3f)) return false;
      width = range / bins;

      array<float, bins + 1> count = {}, soft;
      for (float s : sample)
      {
        const float t = (s - first) / width;
        if (t >= 0 && t <= bins) ++count[(int)(t + .5f)];
      }
      count[0] *= 2;
      count[bins] *= 2;
      for (int pass = 0; pass < 6; ++pass, count = soft)
        for (int i = 0; i <= bins; ++i) soft[i] = .25f * (count[std::max(0, i - 1)] + 2 * count[i] + count[std::min(bins, i + 1)]);

      // Where nearly all values are equal the curve would be so steep that tiny differences turn into
      // contours, so there is a limit; what it cuts off is shared by all
      const float mean = accumulate(count.begin(), count.end(), 0.f) / (bins + 1), most = 5;
      float all = 0;
      for (int i = 0; i <= bins; ++i)
      {
        const float t = count[i] / mean;
        slope[i] = 1 - evenness + evenness * (t / sqrtf(1 + t*t / (most*most)) + .05f);
        all += i && i < bins ? slope[i] : .5f * slope[i];
      }
      const float ends = .015f; // for the tails
      for (float& s : slope) s *= (1 - 2 * ends) / (all * width);
      level[0] = ends;
      for (int i = 0; i < bins; ++i) level[i + 1] = level[i] + .5f * width * (slope[i] + slope[i + 1]);
      return true;
    }

    float operator()(float value) const
    {
      const float t = (value - first) / width;
      if (t <= 0) return level[0] * expf(t * width * slope[0] / level[0]);
      if (t >= bins) return 1 - (1 - level[bins]) * expf((bins - t) * width * slope[bins] / (1 - level[bins]));
      const int i = std::min(bins - 1, (int)t);
      const float f = t - i;
      return level[i] + width * f * (slope[i] + .5f * f * (slope[i + 1] - slope[i]));
    }
  };

  // Goes from -size to size and back at an even pace, with rounded turns.
  inline Dual fold(const Dual& u, float size)
  {
    const float pace = pi / (2 * size);
    const Dual s = .985f * sine(pace * u);
    return chain(s, asinf(s.v) / pace, 1 / (pace * sqrtf(1 - s.v * s.v)));
  }

  // What the formulas start from: a value for every point of the plane, never far from 0 and nowhere
  // steeper than about 1, so that the edges of an image are no finer than its middle.
  struct Source
  {
    enum Type { Line, Circles, Star, Diamonds, Boxes, Hills, Arms, Types };
    Type type;
    float c, s;        // direction
    float x, y;        // centre
    float size, shift; // of the folds
    float pace;        // slow ones change the pattern from one side of the image to the other
    int arms;
    Ripples hills;

    Source()
    {
      const int roll = randint(100);
      type = roll < 48 ? Line : roll < 66 ? Circles : roll < 73 ? Star : roll < 79 ? Diamonds : roll < 84 ? Boxes : roll < 94 ? Hills : Arms;
      Turn(randint(3) ? pi / 4 * randint(4) : randrange(0, pi)); // mostly upright, level or diagonal
      x = 5 * randfloat2();
      y = 5 * randfloat2();
      size = randrange(2, 5);
      shift = randrange(-5, 5);
      arms = 2 + randint(5);
      hills = Ripples(5, randrange(5, 10));
      const int speed = randint(10);
      pace = speed < 6 ? 1 : speed < 9 ? randrange(.2f, .6f) : randrange(1.4f, 2.2f);
    }
    void Turn(float angle) { c = cosf(angle); s = sinf(angle); }

    // folded: the plane is already, so this must not fold again
    Dual operator()(const Dual& px, const Dual& py, bool folded) const
    {
      const Dual dx = px - x * (folded ? .4f : 1), dy = py - y * (folded ? .4f : 1);
      const Dual u = c * dx + s * dy, v = c * dy - s * dx;
      Dual value;
      switch (type)
      {
      case Line: value = u; break;
      case Circles: value = length(u, v) - 2; break;
      case Star: value = length(u, v) * (1 + .35f * spokes(u, v, arms).re) - 2; break;
      case Diamonds: value = magnitude(u) + magnitude(v) - 2; break;
      case Boxes: value = larger(magnitude(u), magnitude(v)) - 2; break;
      case Hills:
        {
          value = 0;
          for (const Ripples::Wave& w : hills.waves) value = value + sine(pace * (w.x * px + w.y * py) + w.phase);
          return 1.1f * value;
        }
      default: return 2.5f * spokes(u, v, arms).re;
      }
      value = pace * value;
      return folded ? value : fold(value + shift, size);
    }

    void Vary(float amount)
    {
      const float turn = drift(.5f * amount), before = c;
      c = c * cosf(turn) - s * sinf(turn);
      s = s * cosf(turn) + before * sinf(turn);
      x += drift(2 * amount);
      y += drift(2 * amount);
      size *= stretch(.4f * amount);
      shift += drift(2 * amount);
      if (chance(.2f * amount)) arms = 2 + randint(5);
      hills.Vary(amount);
    }
  };

  // The functions and sources of one picture. Its formula refers to them by their place in here, so
  // when one of them is exchanged, the formula changes wherever it is used.
  struct Vocabulary
  {
    struct Word { int function; float weight; };
    vector<Word> words[3]; // of one, two and three values
    vector<Source> sources;
    PoolSize pool;

    explicit Vocabulary(int generation) : pool(poolOf(generation))
    {
      const int counts[3] = { 3 + randint(6), 2 + randint(4), std::max(0, randint(5) - 2) };
      for (int i = 0; i < 3; ++i)
      {
        for (int n = 0; n < counts[i]; ++n) words[i].push_back({ NewFunction(i), randrange(.5f, 1.5f) });
        if (counts[i] > 1 && randint(2)) words[i][0].weight *= randrange(3, 7); // a favourite
      }
      const int n = 2 + randint(3);
      for (int i = 0; i < n; ++i) sources.emplace_back();
      // two lines across each other, or many formulas would only run one way
      sources[0].type = Source::Line;
      if (sources[1].type == Source::Line) sources[1].Turn(atan2f(sources[0].s, sources[0].c) + (randint(3) ? pi / 2 : pi / 3));
    }

    // one that isn't there yet
    int NewFunction(int list) const
    {
      for (;;)
      {
        const int f = randint(pool.count[list]);
        bool known = false;
        for (const Word& w : words[list]) known |= w.function == f;
        if (!known) return f;
      }
    }

    int Pick(int list) const
    {
      float all = 0;
      for (const Word& w : words[list]) all += w.weight;
      float at = all * randfloat();
      for (int i = 0; i < (int)words[list].size(); ++i)
        if ((at -= words[list][i].weight) < 0) return i;
      return (int)words[list].size() - 1;
    }

    // other functions for some of them; count: how many
    void Exchange(int count)
    {
      for (int i = 0; i < count; ++i)
      {
        const int roll = randint(5), list = roll < 2 ? 0 : roll < 4 || words[2].empty() ? 1 : 2;
        words[list][Pick(list)].function = NewFunction(list);
      }
    }
  };

  // a random tree
  class Tree
  {
    int arity; // 0: a source, or a constant if there is no word
    int word;
    float k, scale, shift; // of what goes into a function of one value, or the constant
    unique_ptr<Tree> parts[3];
  public:
    Tree(const Vocabulary& v, int depth, float single, bool whole = false) // single: how often a function has one value
    {
      const int roll = randint(100);
      const bool leaf = !whole && (depth < 2 || roll < (depth < 4 ? 8 : 0));
      word = 0;
      k = .9999f * randfloat();
      scale = expf(.7f * randfloat2());
      shift = randint(3) ? 0 : 3 * randfloat2();
      if (leaf)
      {
        arity = 0;
        word = randint(20) ? randint((int)v.sources.size()) : -1;
        return;
      }
      arity = randfloat() < single ? 1 : v.words[2].size() && randint(5) == 0 ? 3 : 2;
      word = v.Pick(arity - 1);
      for (int i = 0; i < arity; ++i)
        for (int n = 0; n < 20; ++n)
        {
          parts[i].reset(new Tree(v, depth - 1, single));
          if (!parts[i]->IsConstant() && (!i || !parts[i]->Same(*parts[i - 1]))) break;
        }
    }

    bool IsConstant() const { return !arity && word < 0; }
    bool Same(const Tree& other) const { return !arity && !other.arity && word == other.word; }

    Dual Eval(const Vocabulary& v, const Dual* sources, float limit) const
    {
      if (!arity) return word < 0 ? Dual(shift) : sources[word];
      Dual in[3];
      for (int i = 0; i < arity; ++i) in[i] = parts[i]->Eval(v, sources, limit);
      if (arity == 1) in[0] = scale * in[0] + shift;
      return apply(pools[arity - 1][v.words[arity - 1][word].function], in, arity, k, limit);
    }

    void Vary(float amount)
    {
      k = std::max(0.f, std::min(.9999f, k + drift(.5f * amount)));
      scale *= stretch(.5f * amount);
      shift += drift(1.5f * amount);
      for (auto& p : parts)
        if (p) p->Vary(amount);
    }

    void Regrow(const Vocabulary& v, int depth, float single)
    {
      if (!arity) return;
      unique_ptr<Tree>& part = parts[randint(arity)];
      if (part->arity && randint(3)) part->Regrow(v, depth - 1, single);
      else part.reset(new Tree(v, std::max(2, depth - 1), single));
    }

    void Count(const Vocabulary& v, vector<float>& functions, vector<int>& sources) const
    {
      if (!arity)
      {
        if (word >= 0) ++sources[word];
        return;
      }
      int at = v.words[arity - 1][word].function;
      for (int i = 0; i < arity - 1; ++i) at += v.pool.count[i];
      ++functions[at];
      for (int i = 0; i < arity; ++i) parts[i]->Count(v, functions, sources);
    }

    void Print(const Vocabulary& v, ostream& os) const
    {
      static const char* const names[] = { "line", "circles", "star", "diamonds", "boxes", "hills", "arms" };
      if (!arity)
      {
        if (word < 0) os << shift;
        else os << names[v.sources[word].type] << word;
        return;
      }
      os << pools[arity - 1][v.words[arity - 1][word].function].name << "(";
      for (int i = 0; i < arity; ++i)
      {
        if (i) os << ", ";
        parts[i]->Print(v, os);
      }
      os << ")";
    }
  };
}

namespace fields
{
  class Spoken : public Field
  {
    smooth::Vocabulary vocabulary;
    unique_ptr<smooth::Tree> tree;
    int depth;
    float single;         // how often a function has one value
    float density, scale; // of the plane, so that the detail is about as fine as was asked for
    float limit;          // the fastest change that is still drawn, on the plane of the formula
    float offsetX, offsetY;
    // one time out of two the whole plane is folded, like patterned cloth; otherwise each source
    // folds at its own distance, and nothing ever repeats exactly
    bool folded;
    float boxX, boxY;
    float oneWay;         // how much all of it may run in one direction, 0 .. 1
    vector<int> used;     // how often the formula uses each source

    smooth::Dual At(float x, float y, float most) const
    {
      using smooth::Dual;
      Dual u(x * scale + offsetX, 1, 0), v(y * scale + offsetY, 0, 1);
      if (folded)
      {
        u = smooth::fold(u, boxX);
        v = smooth::fold(v, boxY);
      }
      Dual sources[4];
      for (size_t i = 0; i < vocabulary.sources.size(); ++i)
        if (used[i]) sources[i] = vocabulary.sources[i](u, v, folded);
      return tree->Eval(vocabulary, sources, most);
    }

    // chooses the scale; false if there is too little to see
    bool Fit()
    {
      Count();
      limit = 1e9f;
      scale = density / 8;
      vector<smooth::Dual> sample;
      for (int pass = 0; pass < 3; ++pass)
      {
        const int n = pass < 2 ? 20 : 32;
        sample.resize(n * n);
        float mean = 0, away = 0, slope = 0, xx = 0, yy = 0, xy = 0;
        for (int i = 0; i < n * n; ++i)
        {
          sample[i] = At(12 * (i % n + .5f) / n - 6, 12 * (i / n + .5f) / n - 6, limit);
          mean += sample[i].v / (n * n);
        }
        for (const smooth::Dual& s : sample)
        {
          away += fabsf(s.v - mean) / (n * n);
          slope += sqrtf(s.Slope2()) / (n * n);
          xx += s.x * s.x;
          yy += s.y * s.y;
          xy += s.x * s.y;
        }
        if (away < .05f) return false;
        if (pass == 2 && hypotf(xx - yy, 2 * xy) > oneWay * (xx + yy)) return false; // streaks
        const float waves = slope / away; // how fast a plain wave with as much detail would be
        scale = std::max(.12f, std::min(4.f, 2 * pi * density / 12 / std::max(.05f, waves)));
        limit = 2 * pi * std::min(45.f, std::max(24.f, 5 * density)) / 12 / scale;
      }
      // empty parts: the middle half of the values must not be nearly one value
      vector<float> values;
      for (const smooth::Dual& s : sample) values.push_back(s.v);
      sort(values.begin(), values.end());
      const size_t n = values.size();
      return values[n * 3 / 4] - values[n / 4] > .06f * (values[n * 98 / 100] - values[n * 2 / 100]);
    }

    vector<float> Count()
    {
      vector<float> functions(vocabulary.pool.count[0] + vocabulary.pool.count[1] + vocabulary.pool.count[2]);
      used.assign(vocabulary.sources.size(), 0);
      tree->Count(vocabulary, functions, used);
      return functions;
    }

    void Grow()
    {
      for (int i = 0; i < 12; ++i)
      {
        tree.reset(new smooth::Tree(vocabulary, depth, single, true));
        if (Fit() && used.size() - count(used.begin(), used.end(), 0) > 1) return;
      }
    }
  public:
    Spoken(float density, int most, int generation) : vocabulary(generation), density(density * expf(randrange(-.8f, .4f)))
    {
      depth = std::min(most, 3 + randint(2) + randint(3));
      single = randrange(.2f, .55f);
      offsetX = 20 * randfloat2();
      offsetY = 20 * randfloat2();
      folded = randint(2) == 0;
      oneWay = randrange(.35f, .9f);
      boxX = randrange(1.5f, 4);
      boxY = randint(3) ? randrange(1.5f, 4) : boxX;
      Grow();
    }

    float Value(float x, float y) const override { return At(x, y, limit).v; }
    // step: the size of a pixel; waves that are finer fade out
    float Sharp(float x, float y, float step) const override { return At(x, y, step > 0 ? std::min(limit, 2.5f / (step * scale)) : limit).v; }
    bool IsSmooth() const override { return true; }

    void Vary(float amount) override
    {
      if (chance(amount)) vocabulary.Exchange(1);
      for (smooth::Source& s : vocabulary.sources) s.Vary(amount);
      tree->Vary(amount);
      density *= stretch(.3f * amount);
      boxX *= stretch(.4f * amount);
      boxY *= stretch(.4f * amount);
      Fit();
    }
    bool Regrow(int) override
    {
      if (randint(2)) vocabulary.Exchange(1 + randint(2));
      else tree->Regrow(vocabulary, depth, single);
      Fit();
      return true;
    }

    void Describe(vector<float>& look) const override
    {
      vector<int> sources(used.size());
      vector<float> functions(look.size());
      tree->Count(vocabulary, functions, sources);
      const float all = accumulate(functions.begin(), functions.end(), 0.f);
      for (size_t i = 0; i < look.size(); ++i) look[i] = functions[i] / std::max(1.f, all);
    }

    void Print(ostream& os) const override
    {
      os << (folded ? "folded " : "");
      tree->Print(vocabulary, os);
    }
  };
}
