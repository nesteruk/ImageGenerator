#pragma once

#include "Random.h"

// Where a point of the image lies in the plane of a pattern. A Space is a short chain of steps.
// Any pattern can be drawn in any space, so none of them may cut the pattern along a visible seam,
// except the rows of bricks, which are meant to be seen.

struct Point
{
  float x, y;
  float pace; // how much faster the pattern changes here than in the plain plane
};

const float pi = 3.14159265f;

inline float smoothstep(float a, float b, float t)
{
  t = std::max(0.f, std::min(1.f, (t - a) / (b - a)));
  return t*t*(3 - 2*t);
}

// goes from 0 to size and back
inline float mirrored(float t, float size)
{
  t /= 2 * size;
  return 2 * size * fabsf(t - floorf(t + .5f));
}

// a number for each cell of a grid; mixed with constants from xxHash and from Chris Wellons' hash-prospector
inline uint32_t hashed(int x, int y, uint32_t seed)
{
  uint32_t h = seed + (uint32_t)x * 0x9E3779B1u ^ ((uint32_t)y * 0x85EBCA77u + 0x27D4EB2Fu);
  h = (h ^ h >> 15) * 0x2C1B3C6Du;
  h = (h ^ h >> 12) * 0x297A2D39u;
  return h ^ h >> 15;
}
inline float share(uint32_t hash) { return (hash & 0xFFFFFF) / 16777216.f; } // 0 .. 1

// The sum of waves in several directions: a smooth, irregular surface, about -1 .. 1, that
// looks the same everywhere. It serves where others use noise.
struct Ripples
{
  struct Wave { float x, y, phase; };
  vector<Wave> waves;

  // length: of a wave; spread: how far the directions differ, 0 .. 1
  Ripples(int count = 0, float length = 1, float spread = 1, float varied = .25f)
  {
    const float direction = randrange(0, pi);
    for (int i = 0; i < count; ++i)
    {
      const float angle = direction + spread * pi * ((i + randfloat()) / count - .5f);
      const float pace = 2 * pi / length * (1 + varied * randfloat2());
      waves.push_back({ pace * cosf(angle), pace * sinf(angle), randrange(0, 2 * pi) });
    }
  }

  float operator()(float x, float y) const
  {
    float sum = 0;
    for (const Wave& w : waves) sum += sinf(w.x * x + w.y * y + w.phase);
    return sum * sqrtf(1.f / waves.size());
  }

  void Vary(float amount)
  {
    const float s = stretch(.4f * amount);
    for (Wave& w : waves)
    {
      w.x *= s;
      w.y *= s;
      w.phase += drift(2 * amount);
    }
  }
};

class Space
{
public:
  enum Type { Tiles, Wedges, Poles, Lens, Floor, Growth, Bend, Swirl };

private:
  struct Step
  {
    Type type;
    int count = 0;           // of wedges or poles, or the kind of tiles
    float x = 0, y = 0;      // a centre
    float turn = 0, size = 1, amount = 0;
    float poleX[3], poleY[3], sign[3];
    Ripples ripples[2];
  };
  enum { Boxes, Columns, Squares, Hexagons, Triangles, Bricks }; // kinds of tiles
  vector<Step> steps;

  static void Fold(float& x, float& y, int wedges, float turn)
  {
    const float wedge = pi / wedges, r = hypotf(x, y);
    float t = atan2f(y, x) - turn;
    t = turn + fabsf(t - 2 * wedge * roundf(t / (2 * wedge)));
    x = r * cosf(t);
    y = r * sinf(t);
  }

  // mirrored tiles of several shapes
  static void Tile(const Step& s, Point& p)
  {
    const float c = cosf(s.turn), n = sinf(s.turn);
    float a = c * p.x + n * p.y, b = c * p.y - n * p.x;
    // the pattern moves on slowly from tile to tile, so that they are not all the same
    const float slowX = s.amount * p.x, slowY = s.amount * p.y;
    switch (s.count)
    {
    case Boxes: a = mirrored(a, s.size); b = mirrored(b, s.size * s.x); break;
    case Columns: a = mirrored(a, s.size); break;
    case Bricks:
      a = mirrored(a + (((int)floorf(b / s.size)) & 1) * s.size, s.size * s.x);
      b = mirrored(b, s.size);
      break;
    case Squares:
      a = mirrored(a, s.size);
      b = mirrored(b, s.size);
      if (b > a) std::swap(a, b);
      break;
    default:
      {
        // to the middle of the nearest hexagon, then into a wedge of it
        const float w = 2 * s.size, h = w * 1.7320508f;
        const float ax = a - w * roundf(a / w), ay = b - h * roundf(b / h);
        const float bx = a - w * (floorf(a / w) + .5f), by = b - h * (floorf(b / h) + .5f);
        const bool first = ax*ax + ay*ay < bx*bx + by*by;
        a = first ? ax : bx;
        b = first ? ay : by;
        Fold(a, b, s.count == Hexagons ? 6 : 3, pi / 6);
      }
    }
    p.x = a + slowX;
    p.y = b + slowY;
  }

  static void Apply(const Step& s, Point& p)
  {
    const float dx = p.x - s.x, dy = p.y - s.y;
    switch (s.type)
    {
    case Tiles: Tile(s, p); break;
    case Wedges: // a kaleidoscope; twisted, it turns with the distance
      {
        float x = dx, y = dy;
        if (s.amount != 0)
        {
          const float t = s.amount * hypotf(x, y), c = cosf(t), n = sinf(t);
          x = c * dx - n * dy;
          y = n * dx + c * dy;
        }
        Fold(x, y, s.count, s.turn);
        p.x = x;
        p.y = y;
        break;
      }
    case Poles: // rays and rings around one to three centres; both get finer towards them
      {
        float angle = 0, height = 0, slopeX = 0, slopeY = 0;
        for (int i = 0; i < s.count; ++i)
        {
          const float x = p.x - s.poleX[i], y = p.y - s.poleY[i], square = x*x + y*y + .04f; // rings don't crowd at the very centre
          angle += s.sign[i] * atan2f(y, x);
          height += .5f * s.sign[i] * logf(square);
          slopeX += s.sign[i] * x / square;
          slopeY += s.sign[i] * y / square;
        }
        p.x = s.size * mirrored(angle + s.amount * height + s.turn, pi / s.x); // s.x: rays
        p.y = s.size * height;
        p.pace *= s.size * hypotf(slopeX, slopeY) * (1 + .5f * fabsf(s.amount));
        break;
      }
    case Lens:
      {
        const float square = dx*dx + dy*dy, f = s.amount + (1 - s.amount) * square / (square + s.size * s.size);
        p.x = s.x + dx * f;
        p.y = s.y + dy * f;
        p.pace *= f;
        break;
      }
    case Floor: // a plane that goes away to a horizon, and its reflection above
      {
        const float c = cosf(s.turn), n = sinf(s.turn);
        const float across = c * dx + n * dy, away = fabsf(c * dy - n * dx) + 1.1f;
        p.x = s.size * across / away;
        p.y = s.size * s.size / away;
        p.pace *= std::max(s.size / away, s.size * s.size / (away * away));
        break;
      }
    case Growth: // steadily larger from one side to the other, along arcs
      {
        const float c = cosf(s.turn), n = sinf(s.turn);
        const float along = c * p.x + n * p.y, across = c * p.y - n * p.x, f = expf(s.amount * std::min(along, 20.f));
        p.x = f * cosf(s.amount * across) / s.amount;
        p.y = f * sinf(s.amount * across) / s.amount;
        p.pace *= f;
        break;
      }
    case Bend:
      {
        const float x = s.ripples[0](p.x, p.y), y = s.ripples[1](p.x, p.y);
        p.x += s.amount * x;
        p.y += s.amount * y;
        break;
      }
    case Swirl:
      {
        const float t = s.amount * expf(-(dx*dx + dy*dy) / (s.size * s.size)), c = cosf(t), n = sinf(t);
        p.x = s.x + c * dx - n * dy;
        p.y = s.y + n * dx + c * dy;
      }
    }
  }

public:
  void Add(Type type)
  {
    Step s;
    s.type = type;
    s.turn = randrange(0, 2 * pi);
    // often off the middle, and now and then outside the image
    const float reach = randint(4) ? 3.5f : 8.f;
    s.x = randint(5) ? reach * randfloat2() : 0;
    s.y = randint(5) ? reach * randfloat2() : 0;
    switch (type)
    {
    case Tiles:
      s.count = randint(12);
      s.count = s.count < 2 ? Boxes : s.count < 4 ? Columns : s.count < 6 ? Squares : s.count < 8 ? Hexagons : s.count < 11 ? Triangles : Bricks;
      if (randint(3) == 0) s.turn = 0;
      s.size = 1.3f * powf(3.2f, randfloat());
      s.x = randrange(.6f, 1.8f);
      s.amount = randint(3) ? randrange(.04f, .3f) : 0;
      break;
    case Wedges:
      {
        const int counts[] = { 1, 2, 3, 3, 4, 4, 5, 5, 6, 7, 8, 10, 12 };
        s.count = counts[randint(13)];
        s.amount = randint(3) ? 0 : .35f * randfloat2();
        break;
      }
    case Poles:
      s.count = randint(2) ? 1 : 2 + randint(2);
      for (int i = 0; i < 3; ++i)
      {
        s.poleX[i] = i ? 6 * randfloat2() : s.x;
        s.poleY[i] = i ? 6 * randfloat2() : s.y;
        s.sign[i] = randint(2) || !i ? 1.f : -1.f;
      }
      s.x = 1.f + randint(randint(2) ? 4 : 11); // rays
      s.size = randrange(3, 5.5f);
      s.amount = randint(3) ? 1.6f * randfloat2() : 0;
      break;
    case Lens:
      s.amount = randint(3) ? randrange(.3f, .6f) : randrange(1.5f, 2.2f);
      s.size = randrange(2.5f, 5);
      break;
    case Floor:
      s.size = randrange(3, 5);
      if (randint(2)) s.turn = 0;
      break;
    case Growth: s.amount = randrange(.09f, .2f); break;
    case Bend:
      s.amount = randrange(.25f, 1);
      for (Ripples& r : s.ripples) r = Ripples(3, randrange(6, 14));
      break;
    case Swirl:
      s.amount = (randint(2) ? 1 : -1) * randrange(.8f, 2.4f);
      s.size = randrange(3, 6);
    }
    steps.push_back(s);
  }

  Point operator()(float x, float y) const
  {
    Point p = { x, y, 1 };
    for (const Step& s : steps) Apply(s, p);
    return p;
  }

  void Vary(float amount)
  {
    for (Step& s : steps)
    {
      s.turn += drift(.8f * amount);
      if (s.type != Bend) s.size *= stretch(.5f * amount);
      s.amount *= stretch(.6f * amount);
      for (int i = 0; i < 3; ++i)
      {
        s.poleX[i] += drift(3 * amount);
        s.poleY[i] += drift(3 * amount);
      }
      if (s.type == Poles)
      {
        if (chance(.4f * amount)) s.x = std::max(1.f, s.x + (randint(2) ? 1 : -1)); // whole, or there is a seam
      }
      else if (s.type == Tiles) s.x *= stretch(.4f * amount);
      else
      {
        s.x += drift(3 * amount);
        s.y += drift(3 * amount);
      }
      if (s.type == Wedges && chance(.4f * amount)) s.count = std::max(1, s.count + (randint(2) ? 1 : -1));
      for (Ripples& r : s.ripples) r.Vary(amount);
    }
  }

  bool Has(Type type) const
  {
    for (const Step& s : steps)
      if (s.type == type) return true;
    return false;
  }

  void Print(ostream& os) const
  {
    static const char* const names[] = { "tiles", "wedges", "poles", "lens", "floor", "growth", "bend", "swirl" };
    for (const Step& s : steps)
    {
      os << names[s.type];
      if (s.type <= Poles) os << s.count;
      os << " ";
    }
  }
};
