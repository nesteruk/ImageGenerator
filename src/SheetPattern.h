#pragma once

#include "Random.h"
#include "Equalizer.h"

// The patterns of the first contact sheets (build/samples/sheets-1): mirrored tiles, kaleidoscopes,
// spirals, older formulas and grids. This is the generator as it was then, so the seeds of those
// sheets still draw the same pictures. The order of the random calls and of the functions matters.
namespace sheets
{
  const int inputCount = 4; // what these are depends on the pattern, see Pattern::Inputs

  typedef float (*unaryFunction)(float);
  typedef float (*binaryFunction)(float, float);
  const int unaryCount = 10, binaryCount = 9;

  // a pool of functions
  struct Pool { unaryFunction unary[unaryCount]; binaryFunction binary[binaryCount]; };

  // none of these gets steeper with distance from the origin
  const Pool calm =
  {
    {
      [](float x) { return sinf(x); },
      [](float x) { return cosf(x); },
      [](float x) { return 1.5f * tanhf(2 * sinf(x)); },
      [](float x) { return -x; },
      [](float x) { return 3 * sinf(x) * sinf(x); },
      [](float x) { float s = sinf(x); return 3 * s*s*s; },
      [](float x) { return fabsf(x); },
      [](float x) { return 2 * sqrtf(fabsf(sinf(x)) + .1f); },
      [](float x) { return 3 * sinf(x / 2); },
      [](float x) { return 4 * fabsf(x / 4 - floorf(x / 4 + .5f)) - 1; }, // triangle wave
    },
    {
      [](float a, float b) { return a + b; },
      [](float a, float b) { return a - b; },
      [](float a, float b) { return 3 * sinf(a) * sinf(b); },
      [](float a, float b) { return 2 * sinf(4 * sinf(a) * sinf(b)); }, // cells with rings inside
      [](float a, float b) { return std::max(a, b); },
      [](float a, float b) { return std::min(a, b); },
      [](float a, float b) { return 2 * sinf(a + b); },
      [](float a, float b) { return 2 * sinf(a) * cosf(b); },
      [](float a, float b) { return hypotf(a, b); },
    }
  };

  // The kind of functions the first versions used. The plain products and powers get steeper
  // with distance from the origin, so only the score keeps the edges of the image from being too fine.
  const Pool plain =
  {
    {
      [](float x) { return sinf(x); },
      [](float x) { return cosf(x); },
      [](float x) { return tanhf(x); },
      [](float x) { return -x; },
      [](float x) { return x*x; },
      [](float x) { return x*x*x; },
      [](float x) { return fabsf(x); },
      [](float x) { return sqrtf(fabsf(x)); },
      [](float x) { return 3 * sinf(x / 2); },
      [](float x) { return 4 * fabsf(x / 4 - floorf(x / 4 + .5f)) - 1; }, // triangle wave
    },
    {
      [](float a, float b) { return a + b; },
      [](float a, float b) { return a - b; },
      [](float a, float b) { return a * b; },
      [](float a, float b) { return sinf(a*b); },
      [](float a, float b) { return std::max(a, b); },
      [](float a, float b) { return std::min(a, b); },
      [](float a, float b) { return 2 * sinf(a + b); },
      [](float a, float b) { return 2 * sinf(a) * cosf(b); },
      [](float a, float b) { return hypotf(a, b); },
    }
  };

  // a random tree of functions over the inputs
  class Tree
  {
    enum Type { Unary, Binary, Input, Constant };
    Type type;
    int index = 0;
    float value = 0;
    float scale = 1, shift = 0; // of an input; only variations have others
    unique_ptr<Tree> lhs, rhs;
  public:
    explicit Tree(int depth)
    {
      int r = randint(100);
      if (depth < 2 && r < 10)
      {
        value = randfloat2();
        type = Constant;
      }
      else if (depth < 2 || r < 2)
      {
        index = randint(inputCount);
        type = Input;
      }
      else if (r > 50 && depth < 4)
      {
        type = Unary;
        do
        {
          lhs.reset(new Tree(depth - 1));
          index = randint(unaryCount);
        } while (lhs->type == Constant);
      }
      else
      {
        type = Binary;
        do
        {
          lhs.reset(new Tree(depth - 1));
          rhs.reset(new Tree(depth - 1));
        } while (*lhs == *rhs || (lhs->type == Constant && rhs->type == Constant));
        index = randint(binaryCount);
      }
    }

    bool operator==(const Tree& other) const
    {
      if (type != other.type || index != other.index || value != other.value) return false;
      return (!lhs || *lhs == *other.lhs) && (!rhs || *rhs == *other.rhs);
    }

    float Eval(const Pool& pool, const float* inputs) const
    {
      switch (type)
      {
      case Unary: return pool.unary[index](lhs->Eval(pool, inputs));
      case Binary: return pool.binary[index](lhs->Eval(pool, inputs), rhs->Eval(pool, inputs));
      case Input: return inputs[index] * scale + shift;
      default: return value;
      }
    }

    // see RandomFunction::Vary
    void Vary(float amount)
    {
      if (type == Constant) value += drift(amount);
      if (type == Input)
      {
        scale *= stretch(.5f * amount);
        shift += drift(1.5f * amount);
      }
      if (type == Unary && chance(.2f * amount)) index = randint(unaryCount);
      if (type == Binary && chance(.2f * amount)) index = randint(binaryCount);
      if (lhs) lhs->Vary(amount);
      if (rhs) rhs->Vary(amount);
    }

    // for exploration: another tree grows in the place of a part of this one
    void Regrow(int depth)
    {
      Tree* const next = lhs && rhs ? (randint(2) ? lhs : rhs).get() : lhs.get();
      if (next && (next->lhs || randint(2)) && randint(3))
      {
        next->Regrow(depth - 1);
        return;
      }
      unique_ptr<Tree>& place = rhs && randint(2) ? rhs : lhs;
      if (place) place.reset(new Tree(std::max(1, depth - 1)));
    }

    void Print(ostream& os) const
    {
      switch (type)
      {
      case Unary: os << "U" << index << "("; lhs->Print(os); os << ")"; break;
      case Binary: os << "B" << index << "("; lhs->Print(os); os << ","; rhs->Print(os); os << ")"; break;
      case Input: os << "xyrd"[index]; break;
      default: os << value;
      }
    }
  };

  enum Kind { Mirror, Kaleidoscope, Spirals, Older, Grids };

  class Pattern
  {
    typedef array<float, inputCount> Point;
    // finer structure drawn inside some of the shapes
    struct Detail
    {
      enum { None, Cells, Interference, Kinds };
      int kind;
      float amount, rings, phase;
      float waveX[2], waveY[2];
    };
    // A pattern of equal cells whose strength and offset change slowly across the image.
    // Contours of it give dots, dots with rings, dense nested rings and soft glows in turn.
    struct Lattice
    {
      enum { Diamonds, Hexagons, Squares, Arcs, Kinds };
      int kind;
      float waveX[3], waveY[3];
      float directionX, directionY, bend; // where the cells change to, and how far the formula bends that
      float strength, peak, width;        // the most rings, where along the way, and over what distance
      float offset, drift;
    };

    Kind kind;
    unique_ptr<Tree> shape;
    Detail detail;
    Lattice lattice;
    float centreX, centreY;
    float fold, twist, tilt, way, period;
    Equalizer shapeLevels;

    const Pool& Functions() const { return kind == Older ? plain : calm; }

    Point Inputs(float x, float y) const
    {
      switch (kind)
      {
      case Mirror:
        {
          // mirrored tiles, shifted by a slow input that runs across the whole image
          float a = x * cosf(tilt) + y * sinf(tilt), b = y * cosf(tilt) - x * sinf(tilt), slow = .35f * (x * cosf(way) + y * sinf(way));
          auto tile = [this](float t) { t = t / period - floorf(t / period + .5f); return 2 * period * fabsf(t) - period / 2; };
          float ta = tile(a) + .6f * slow, tb = tile(b) + .6f * sinf(slow * 1.7f + 1);
          return {{ ta, tb, hypotf(ta - .15f * centreX, tb - .15f * centreY), slow * 1.5f }};
        }
      case Kaleidoscope:
        {
          // mirrored wedges around the centre
          float dx = x - centreX * .5f, dy = y - centreY * .5f, r = hypotf(dx, dy), wedge = 6.2832f / fold;
          float t = atan2f(dy, dx) + tilt;
          t = fabsf(t - wedge * floorf(t / wedge + .5f));
          float a = r * cosf(t), b = r * sinf(t);
          return {{ a, b * 1.5f, r, hypotf(a - period, b) }};
        }
      case Spirals:
        {
          // rays that twist with the distance from the centre
          float dx = x - centreX, dy = y - centreY, r = hypotf(dx, dy);
          return {{ x, y, r, 2.5f * tanhf(r) * sinf(fold * atan2f(dy, dx) + twist * r) }};
        }
      default:
        return {{ x, y, hypotf(x - centreX, y - centreY), (x + y) * .7071f }};
      }
    }

    float AddDetail(float level, const Point& at) const
    {
      if (detail.kind == Detail::None) return level;
      float turn = 6.2832f * detail.rings * level + detail.phase, wave;
      if (detail.kind == Detail::Cells)
        wave = 1.4f * sinf(detail.waveX[0] * at[0] + detail.waveY[0] * at[1] + turn) * sinf(detail.waveX[1] * at[0] + detail.waveY[1] * at[1]);
      else // two sets of rings
        wave = 1.4f * sinf(detail.waveX[0] * at[2] + turn) * sinf(detail.waveX[1] * hypotf(at[0] + centreX, at[1] + centreY));
      // about half of the shapes get the detail, the others stay calm
      float mask = .5f + .5f * tanhf(3 * sinf(6.2832f * level + detail.phase));
      return level + detail.amount * mask * wave;
    }

    // the lattice; level comes from the formula
    float Evolve(float level, const Point& at) const
    {
      float q[3];
      for (int i = 0; i < 3; ++i) q[i] = lattice.waveX[i] * at[0] + lattice.waveY[i] * at[1];
      float cells;
      switch (lattice.kind)
      {
      case Lattice::Diamonds: cells = .5f * (cosf(q[0]) + cosf(q[1])); break;
      case Lattice::Hexagons: cells = (cosf(q[0]) + cosf(q[1]) + cosf(q[2])) / 2.25f - .33f; break;
      case Lattice::Squares: cells = sinf(q[0] * .7071f) * sinf(q[1] * .7071f); break;
      default: cells = .5f * (cosf(hypotf(lattice.waveX[0], lattice.waveY[0]) * at[2]) + cosf(q[1]));
      }
      // from 0 to 1 along the direction, at the same pace everywhere
      float x = at[0] / homeSize, y = at[1] / homeSize;
      float way = .5f + lattice.directionX * x + lattice.directionY * y + lattice.bend * (level - .5f);
      float away = (way - lattice.peak) / lattice.width;
      float strength = lattice.strength * (.08f + .92f * expf(-away*away));
      return .5f + .5f * sinf(strength * cells + lattice.offset + lattice.drift * way);
    }

  public:
    static constexpr float homeSize = 12; // width and height of the frame these patterns are made for

    float warp, warpX[3], warpY[3];
    float accentX, accentY, accentPhase;

    Pattern(Kind kind, int depth) : kind(kind)
    {
      randint(2); // used to choose between a grid and a free pattern
      shape.reset(new Tree(kind == Grids ? std::min(depth, 3) : depth));
      centreX = randrange(-homeSize / 2, homeSize / 2);
      centreY = randrange(-homeSize / 2, homeSize / 2);
      warp = randint(2) ? randrange(.3f, 1.f) : 0.f;
      for (int i = 0; i < 2; ++i)
      {
        warpX[i] = .5f * randfloat2();
        warpY[i] = .5f * randfloat2();
      }
      warpX[2] = randrange(0, 6.2832f);
      warpY[2] = randrange(0, 6.2832f);
      accentX = 5 * randfloat2() / homeSize;
      accentY = 5 * randfloat2() / homeSize;
      accentPhase = randrange(0, 6.2832f) + homeSize / 2 * (accentX + accentY); // it was measured from a corner
      detail.kind = randint(Detail::Kinds);
      detail.amount = randrange(.15f, .45f);
      detail.rings = randrange(0, 2);
      detail.phase = randrange(0, 6.2832f);
      float angle = randrange(0, 3.1416f), wave = randrange(1.8f, 4.5f);
      for (int i = 0; i < 2; ++i)
      {
        bool cells = detail.kind == Detail::Cells;
        detail.waveX[i] = wave * (cells ? cosf(angle) : 1);
        detail.waveY[i] = wave * (cells ? sinf(angle) : 0);
        angle += randrange(1, 2.1f);
        wave *= randrange(.7f, 1.4f);
      }
      lattice.kind = randint(Lattice::Kinds);
      float count = randrange(5, 10.5f), axis = randrange(0, 3.1416f); // cells across the default frame
      float spread = lattice.kind == Lattice::Hexagons ? 1.0472f : randrange(1.2f, 1.6f);
      for (int i = 0; i < 3; ++i)
      {
        float pace = 6.2832f * count / homeSize * (i == 1 && lattice.kind != Lattice::Hexagons ? randrange(.75f, 1.2f) : 1);
        lattice.waveX[i] = pace * cosf(axis + i * spread);
        lattice.waveY[i] = pace * sinf(axis + i * spread);
      }
      float direction = randrange(0, 6.2832f);
      float reach = 1 / (fabsf(cosf(direction)) + fabsf(sinf(direction))); // corner to corner
      lattice.directionX = reach * cosf(direction);
      lattice.directionY = reach * sinf(direction);
      lattice.bend = randrange(0, .3f);
      lattice.strength = randrange(40, 75) / count; // small cells get fewer rings, so that every ring stays readable
      lattice.peak = randrange(.3f, .9f);
      lattice.width = randrange(.3f, .55f);
      lattice.offset = randrange(0, 6.2832f);
      lattice.drift = randrange(2, 7);
      if (kind == Mirror || kind == Kaleidoscope || kind == Spirals)
      {
        fold = kind == Kaleidoscope ? 3.f + randint(5) : 2.f + randint(6);
        twist = randrange(-.9f, .9f);
        tilt = randrange(0, 3.1416f);
        way = randrange(0, 6.2832f);
        period = randrange(3, 6);
      }
    }

    // see RandomFunction::Vary
    void Vary(float amount)
    {
      shape->Vary(amount);
      centreX += drift(3 * amount);
      centreY += drift(3 * amount);
      detail.amount *= stretch(amount);
      detail.rings *= stretch(amount);
      detail.phase += drift(3 * amount);
      for (int i = 0; i < 2; ++i)
      {
        const float s = stretch(.5f * amount);
        detail.waveX[i] *= s;
        detail.waveY[i] *= s;
      }
      // all the waves of a grid together, so that it keeps its shape
      const float s = stretch(.6f * amount), turn = drift(amount);
      for (int i = 0; i < 3; ++i)
      {
        const float x = lattice.waveX[i], y = lattice.waveY[i];
        lattice.waveX[i] = s * (x * cosf(turn) - y * sinf(turn));
        lattice.waveY[i] = s * (x * sinf(turn) + y * cosf(turn));
      }
      const float way = drift(2 * amount), x = lattice.directionX, y = lattice.directionY;
      lattice.directionX = x * cosf(way) - y * sinf(way);
      lattice.directionY = x * sinf(way) + y * cosf(way);
      lattice.bend += drift(.4f * amount);
      lattice.strength *= stretch(.5f * amount) / s;
      lattice.peak += drift(.4f * amount);
      lattice.width *= stretch(.6f * amount);
      lattice.offset += drift(3 * amount);
      lattice.drift *= stretch(.6f * amount);
      if (kind == Mirror || kind == Kaleidoscope || kind == Spirals)
      {
        if (chance(.4f * amount)) fold = std::max(2.f, fold + (randint(2) ? 1 : -1)); // a whole number, or there is a seam
        twist += drift(.6f * amount);
        tilt += drift(amount);
        this->way += drift(amount);
        period *= stretch(.5f * amount);
      }
    }

    // for exploration: another part of the formula, or another finer structure
    void Regrow(int depth)
    {
      const int roll = randint(3);
      if (roll == 0 && kind == Grids && lattice.kind != Lattice::Hexagons) // those need other angles
      {
        const int kinds[] = { Lattice::Diamonds, Lattice::Squares, Lattice::Arcs };
        lattice.kind = kinds[randint(3)];
      }
      else if (roll == 0 && kind != Grids)
      {
        detail.kind = (detail.kind + 1 + randint(Detail::Kinds - 1)) % Detail::Kinds;
        float angle = randrange(0, 3.1416f);
        for (int i = 0; i < 2; ++i)
        {
          const float wave = hypotf(detail.waveX[i], detail.waveY[i]);
          const bool cells = detail.kind == Detail::Cells;
          detail.waveX[i] = wave * (cells ? cosf(angle) : 1);
          detail.waveY[i] = wave * (cells ? sinf(angle) : 0);
          angle += randrange(1, 2.1f);
        }
      }
      else shape->Regrow(kind == Grids ? std::min(depth, 3) : depth);
    }

    // the formula alone; Fit needs a sample of it before Value can be used
    float Shape(float x, float y) const { return shape->Eval(Functions(), Inputs(x, y).data()); }
    bool Fit(vector<float> sample) { return shapeLevels.Fit(std::move(sample)); }

    float Value(float x, float y) const
    {
      const Point at = Inputs(x, y);
      const float level = shapeLevels(shape->Eval(Functions(), at.data()), 1);
      return kind == Grids ? Evolve(level, at) : AddDetail(level, at);
    }

    // a grid may have more dark than light, or the other way round
    float Tone(const Equalizer& levels, float value) const
    {
      float even = levels(value, 1);
      return kind == Grids ? (even + value) / 2 : even;
    }

    void Print(ostream& os) const { shape->Print(os); }
  };
}
