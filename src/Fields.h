#pragma once

#include "Space.h"
#include "RandomFunction.hpp"
#include "SheetPattern.h"

// What a pattern is made of. A field gives a value for every point of its plane; the values are
// spread evenly over 0..1 afterwards, so only their order matters. Density is the number of
// waves, cells or shapes across the default frame, 12 units wide.
struct Field
{
  virtual ~Field() {}
  virtual float Value(float x, float y) const = 0;
  // the same for an image whose pixels are step wide; a field that can leaves out what is finer
  virtual float Sharp(float x, float y, float /*step*/) const { return Value(x, y); }
  virtual bool IsSmooth() const { return false; } // whether to spread its values with smooth::Levels
  virtual void Describe(vector<float>& /*look*/) const {} // which functions it uses, to compare it with others
  virtual void Vary(float amount) = 0; // see RandomFunction::Vary
  virtual bool Regrow(int /*depth*/) { return false; } // for exploration: another part in the place of one; false if there are none
  virtual void Print(ostream& os) const = 0;
};

namespace fields
{
  // a place in the plane, so that the origin is nothing special, and half of the time not upright
  struct Placed : Field
  {
    float scale, offsetX, offsetY, turn;
    uint32_t seed;

    explicit Placed(float density) : scale(density / 12), offsetX(40 * randfloat()), offsetY(40 * randfloat()),
      turn(randint(2) ? 0 : randint(3) ? randrange(0, 2 * pi) : pi / 4), seed(rng()()) {}

    void Move(float& x, float& y) const
    {
      const float c = scale * cosf(turn), n = scale * sinf(turn), u = c * x + n * y + offsetX;
      y = c * y - n * x + offsetY;
      x = u;
    }
    void Vary(float amount) override
    {
      scale *= stretch(.4f * amount);
      turn += drift(.5f * amount);
      if (chance(.1f * amount)) seed = rng()();
    }
  };

  // the formulas of RandomFunction.hpp
  class Formula : public Field
  {
    RandomFunction::Part formula;
  public:
    Formula(float density, int depth)
    {
      RandomFunction::Maker maker;
      Layout& layout = maker.layout;
      const float turns[] = { pi / 2, pi / 3, pi / 4, randrange(.15f, 1.5f), 0 };
      const float turn = turns[randint(5)];
      layout.direction[0] = randint(3) ? randrange(0, pi) : 0;
      layout.direction[1] = layout.direction[0] + turn;
      layout.direction[2] = layout.direction[0] - turn;
      for (int i = 0; i < 2; ++i)
      {
        const float reach = randint(2) ? 10.f : 4.f;
        layout.centreX[i] = reach * randfloat2();
        layout.centreY[i] = reach * randfloat2();
      }
      // plain stripes are not worth a picture
      for (int i = 0; i < 20; ++i)
      {
        maker.made.clear();
        maker.symmetric = false;
        formula = maker.Wave(2 + randint(std::max(1, depth - 1)), 2 * pi * density / 12);
        int parts = 0;
        for (auto type : { RandomFunction::Rings, RandomFunction::Spokes, RandomFunction::Phases, RandomFunction::Bend, RandomFunction::Waves,
                           RandomFunction::Contours, RandomFunction::Blend, RandomFunction::Echo, RandomFunction::Fold })
          parts += formula->Has(type);
        if (parts > 1) break;
      }
    }
    float Value(float x, float y) const override { return formula->Eval(x, y); }
    void Vary(float amount) override
    {
      RandomFunction::Changes changes;
      formula->Vary(amount, changes);
    }
    bool Regrow(int) override { RandomFunction::Regrow(formula); return true; }
    void Print(ostream& os) const override { os << *formula; }
  };

  // the patterns of SheetPattern.h
  class Sheet : public Field
  {
    sheets::Pattern pattern;
    const bool older;
    float scale, left, top, box;

    template <typename Function> float At(float x, float y, Function value) const
    {
      x *= scale;
      y *= scale;
      // these get steeper with distance from the origin, so a mirrored piece of the plane has to do
      if (older)
      {
        x = left + mirrored(x + 50, box);
        y = top + mirrored(y + 50, box);
      }
      return value(x, y);
    }

    void Fit()
    {
      vector<float> sample;
      for (float y = -5.9f; y < 6; y += .2f)
        for (float x = -5.9f; x < 6; x += .2f)
          sample.push_back(At(x, y, [this](float u, float v) { return pattern.Shape(u, v); }));
      valid = pattern.Fit(sample);
    }
  public:
    bool valid = false;

    Sheet(sheets::Kind kind, float density, int depth) : pattern(kind, depth), older(kind == sheets::Older)
    {
      scale = density / 7.5f;
      box = randrange(3, 7);
      left = -box * randfloat();
      top = -box * randfloat();
      Fit();
    }
    float Value(float x, float y) const override
    {
      return valid ? At(x, y, [this](float u, float v) { return pattern.Value(u, v); }) : 0;
    }
    void Vary(float amount) override
    {
      pattern.Vary(amount);
      scale *= stretch(.3f * amount);
      Fit();
    }
    bool Regrow(int depth) override
    {
      pattern.Regrow(depth);
      Fit();
      return true;
    }
    void Print(ostream& os) const override { os << "sheet "; pattern.Print(os); }
  };

  // Cells around scattered points: a mosaic, facets, cracks, nested polygons, rings
  class Cells : public Placed
  {
    enum { Domes, Borders, Facets, Mosaic, Rings, Nested, Looks };
    int look, metric;
    float jitter, rings;
    bool rows; // every other row shifted: hexagons
    Ripples slow;

    float Distance(float x, float y) const
    {
      x = fabsf(x);
      y = fabsf(y);
      return metric < 3 ? hypotf(x, y) : metric == 3 ? .75f * (x + y) : std::max(x, y);
    }
  public:
    explicit Cells(float density, bool regular = false) : Placed(density), look(randint(Looks)), metric(randint(5)),
      jitter(randint(4) && !regular ? randrange(.3f, .8f) : 0), rings(randrange(1, 3.5f)), rows(randint(2) == 0), slow(3, randrange(4, 9))
    {
      if (look == Rings || look == Nested) scale *= .6f;
    }
    float Value(float x, float y) const override
    {
      Move(x, y);
      const int row = (int)floorf(y);
      float nearest = 1e9f, second = 1e9f, dx = 0, dy = 0;
      uint32_t cell = 0;
      for (int j = row - 1; j <= row + 1; ++j)
      {
        const float shift = rows && j & 1 ? .5f : 0;
        const int column = (int)floorf(x - shift);
        for (int i = column - 1; i <= column + 1; ++i)
        {
          const uint32_t h = hashed(i, j, seed);
          const float cx = i + shift + .5f + jitter * (share(h) - .5f), cy = j + .5f + jitter * (share(h * 0x9E3779B1u >> 4) - .5f);
          const float d = Distance(x - cx, y - cy);
          if (d < nearest)
          {
            second = nearest;
            nearest = d;
            dx = x - cx;
            dy = y - cy;
            cell = h;
          }
          else second = std::min(second, d);
        }
      }
      const float own = share(cell * 0x85EBCA77u >> 3), turn = 2 * pi * own;
      switch (look)
      {
      case Domes: return nearest;
      case Borders: return std::min(second - nearest, .45f + .1f * (second - nearest));
      case Facets: return cosf(turn) * dx + sinf(turn) * dy + .5f * own;
      case Mosaic: return own + .25f * smoothstep(0, .12f, second - nearest) + .2f * nearest;
      case Rings: return cosf(2 * pi * rings * nearest + turn + 2 * slow(x, y));
      default: return cosf(2 * pi * rings * (second - nearest) + turn);
      }
    }
    void Vary(float amount) override
    {
      Placed::Vary(amount);
      if (jitter > 0) jitter = std::min(.8f, jitter * stretch(amount));
      rings *= stretch(.5f * amount);
      if (chance(.15f * amount)) look = randint(Looks);
      if (chance(.15f * amount)) metric = randint(5);
    }
    void Print(ostream& os) const override { os << "cells" << look; }
  };

  // Square tiles with a motif each, turned in order or at random. Arcs join from tile to tile.
  class Tiles : public Placed
  {
    enum { Arcs, Halves, Quarters, Leaves, Stripes, Dots, Boxes, Plain, Motifs };
    int motif[3], kinds, rings;
    int order[4]; // how the tiles of a block of 2 x 2 are turned
    bool ordered;
    float split, tones; // share of the tiles that are cut in four; how much their tones differ

    static float Edge(float distance) { return smoothstep(-.03f, .03f, distance); }

    float Motif(int m, float u, float v) const
    {
      const float k = 2 * pi * rings;
      switch (m)
      {
      case Arcs: return cosf(k * (std::min(hypotf(u, v), hypotf(1 - u, 1 - v)) - .5f));
      case Halves: return Edge(u - v) * (.6f + .4f * u) - .3f;
      case Quarters: return hypotf(u, v) < 1 ? cosf(pi * (2 * rings - 1) * hypotf(u, v)) : -1;
      case Leaves: return Edge(1 - std::max(hypotf(u, v), hypotf(1 - u, 1 - v))) * (.5f + .5f * fabsf(u - v)) * 2 - 1;
      case Stripes: return cosf(k * (u + v));
      case Dots: return cosf(k * std::min(.5f, hypotf(u - .5f, v - .5f)));
      case Boxes: return cosf(k * std::max(fabsf(u - .5f), fabsf(v - .5f)));
      default: return u - .5f;
      }
    }
  public:
    explicit Tiles(float density, bool regular = false) : Placed(.7f * density), kinds(1 + randint(3)), rings(1 + randint(3)),
      ordered(randint(5) < 2 || regular), split(randint(2) ? randrange(.25f, .6f) : 0), tones(randint(2) ? randrange(.3f, 1.2f) : 0)
    {
      for (int& m : motif) m = randint(Motifs);
      if (kinds == 1 && motif[0] == Plain) motif[0] = Arcs;
      for (int& o : order) o = randint(4);
    }
    float Value(float x, float y) const override
    {
      Move(x, y);
      int i = (int)floorf(x), j = (int)floorf(y);
      uint32_t h = hashed(i, j, seed);
      float u = x - i, v = y - j;
      for (int level = 0; level < 2 && share(h * 0x9E3779B1u >> 5) < split; ++level)
      {
        u *= 2;
        v *= 2;
        i = 2 * i + (u >= 1);
        j = 2 * j + (v >= 1);
        u -= u >= 1;
        v -= v >= 1;
        h = hashed(i, j, seed + level + 1);
      }
      const int turn = ordered ? order[(i & 1) + 2 * (j & 1)] : h >> 24 & 3;
      if (turn & 1) std::swap(u, v), u = 1 - u;
      if (turn & 2) u = 1 - u, v = 1 - v;
      const uint32_t which = ordered ? (uint32_t)(i + 2 * j) & 0xFFFF : h >> 8 & 0xFFFF;
      return Motif(motif[which % kinds], u, v) + tones * (share(h * 0x85EBCA77u >> 6) - .5f);
    }
    void Vary(float amount) override
    {
      Placed::Vary(amount);
      if (chance(.3f * amount)) motif[randint(3)] = randint(Motifs);
      if (chance(.3f * amount)) order[randint(4)] = randint(4);
      if (chance(.2f * amount)) rings = 1 + randint(3);
      split *= stretch(amount);
      tones *= stretch(amount);
    }
    void Print(ostream& os) const override
    {
      os << "tiles";
      for (int i = 0; i < kinds; ++i) os << motif[i];
    }
  };

  // Shapes that lie on top of each other: scales in rows, or scattered pebbles, petals and rings
  class Shapes : public Placed
  {
    enum { Rings, Domes, Shaded, Rims, Looks };
    int look, outline, rings;
    float jitter, radius, varied, tones;
    bool rows; // each row covers the one before
  public:
    explicit Shapes(float density) : Placed(.75f * density), look(randint(Looks)), outline(randint(5)), rings(1 + randint(4)),
      jitter(0), radius(randrange(.55f, 1.15f)), varied(0), tones(randint(2) ? randrange(.3f, 1.2f) : .15f), rows(randint(8) == 0)
    {
      if (rows) radius = randrange(.8f, 1.1f);
      else
      {
        jitter = randrange(.4f, 1);
        varied = randrange(0, .75f);
      }
    }
    float Value(float x, float y) const override
    {
      Move(x, y);
      if (rows) y *= 2;
      const int row = (int)floorf(y);
      float top = -1, value = -1.2f;
      for (int j = row - 2; j <= row + 2; ++j)
      {
        const float shift = j & 1 ? .5f : 0;
        const int column = (int)floorf(x - shift);
        for (int i = column - 1; i <= column + 1; ++i)
        {
          const uint32_t h = hashed(i, j, seed);
          const float height = rows ? j - row + 3.f : share(h * 0x85EBCA77u >> 5);
          if (height < top) continue;
          float dx = x - (i + shift + .5f + jitter * (share(h) - .5f)), dy = y - (j + .5f + jitter * (share(h * 0x9E3779B1u >> 4) - .5f));
          if (rows) dy *= .5f;
          const float own = share(h * 0x27D4EB2Fu >> 7), size = radius * (1 - varied * own);
          float d;
          if (outline < 2 || rows) d = hypotf(dx, dy);
          else if (outline == 2) d = std::max(fabsf(dx), .5f * fabsf(dx) + .866f * fabsf(dy));                     // hexagons
          else if (outline == 3) { const float a = dx*dx, b = dy*dy; d = sqrtf(sqrtf(a*a + b*b)); }                 // rounded boxes
          else // petals
          {
            const float c = cosf(2 * pi * own), n = sinf(2 * pi * own);
            d = hypotf(c * dx + n * dy, 2.2f * (c * dy - n * dx));
          }
          d /= size;
          if (d > 1) continue;
          top = height;
          const float tone = tones * (own - .5f);
          switch (look)
          {
          case Rings: value = cosf(pi * (2 * rings - 1) * d) + tone; break;
          case Domes: value = 2 * sqrtf(1 - d*d) - 1 + tone; break;
          case Shaded: value = .8f * (dx + dy) / size + tone; break;
          default: value = (d > .82f ? -.8f : .5f + .3f * d) + tone;
          }
        }
      }
      return value;
    }
    void Vary(float amount) override
    {
      Placed::Vary(amount);
      radius *= stretch(.4f * amount);
      radius = std::min(1.2f, radius);
      jitter = std::min(1.f, jitter * stretch(amount));
      varied = std::min(.8f, varied * stretch(amount));
      tones *= stretch(amount);
      if (chance(.2f * amount)) look = randint(Looks);
      if (chance(.2f * amount)) rings = 1 + randint(4);
      if (chance(.15f * amount)) outline = randint(5);
    }
    void Print(ostream& os) const override { os << "shapes" << look << outline << (rows ? "rows" : ""); }
  };

  // Many waves of one length in different directions: labyrinths, spots, dunes, grain, maps
  class Flow : public Placed
  {
    enum { Labyrinth, Spots, Map, Grain, Ridges, Looks };
    int look;
    Ripples ripples, slow;
    float amount, paceX, paceY;
  public:
    explicit Flow(float density) : Placed(density), look(randint(Looks))
    {
      const float angle = randrange(0, pi);
      paceX = 2 * pi * cosf(angle);
      paceY = 2 * pi * sinf(angle);
      const bool single = look == Labyrinth || look == Spots;
      amount = look == Map ? randrange(3, 7) : look == Grain ? randrange(2, 7) : 1;
      ripples = Ripples(single ? 11 : 5, single ? 1 : look == Grain ? randrange(4, 9) : randrange(3, 6), randint(3) ? 1 : randrange(.15f, .5f), single ? .08f : .4f);
      slow = Ripples(3, randrange(6, 12));
    }
    float Value(float x, float y) const override
    {
      Move(x, y);
      const float r = ripples(x, y);
      switch (look)
      {
      case Labyrinth: return tanhf(3 * r);
      case Spots: return tanhf(2.5f * (r - .5f - .6f * slow(x, y)));
      case Map: return sinf(amount * r);
      case Grain: return sinf(paceX * x + paceY * y + amount * r);
      default: return -fabsf(r) - .4f * fabsf(slow(2 * x, 2 * y));
      }
    }
    void Vary(float amount) override
    {
      Placed::Vary(amount);
      ripples.Vary(amount);
      slow.Vary(amount);
      this->amount *= stretch(.5f * amount);
    }
    void Print(ostream& os) const override { os << "flow" << look; }
  };

  // Bands that go over and under each other
  class Weave : public Placed
  {
    int binding, lines;
    float width, tones, sides;
  public:
    explicit Weave(float density) : Placed(density), binding(randint(4)), lines(randint(2) ? 0 : 1 + randint(3)),
      width(randrange(.55f, .95f)), tones(randrange(0, 1.2f)), sides(randrange(0, .8f)) {}
    float Value(float x, float y) const override
    {
      Move(x, y);
      const int i = (int)floorf(x), j = (int)floorf(y);
      const float u = x - i - .5f, v = y - j - .5f;
      const bool upright = binding == 0 ? (i + j) & 1 : binding == 1 ? (i + j) & 2 : binding == 2 ? (i + 2 * j) % 5 < 2 : hashed(i, j, seed) >> 9 & 1;
      const bool inUpright = fabsf(u) < width / 2, inLevel = fabsf(v) < width / 2;
      if (!inUpright && !inLevel) return -1.5f;
      const bool shown = inUpright && (upright || !inLevel);
      const float across = (shown ? u : v) / width, along = shown ? v : u;
      const bool above = shown == upright;
      const float own = share(hashed(shown ? i : j, shown, seed + 7));
      float value = tones * (own - .5f) + (shown ? sides : -sides) * .5f;
      value += lines ? .5f * cosf(2 * pi * lines * across) : .9f * cosf(pi * across) - .5f;
      return value - (above ? .5f * along * along : .9f * (.6f - fabsf(along))); // it dips where it goes under
    }
    void Vary(float amount) override
    {
      Placed::Vary(amount);
      width = std::min(.97f, width * stretch(.4f * amount));
      tones += drift(amount);
      sides += drift(amount);
      if (chance(.2f * amount)) binding = randint(4);
      if (chance(.2f * amount)) lines = randint(4);
    }
    void Print(ostream& os) const override { os << "weave" << binding; }
  };
}
