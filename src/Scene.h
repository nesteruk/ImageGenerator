#pragma once

#include "Vocabulary.h"
#include "Equalizer.h"
#include "ColoringAlgorithm.h"

struct Frame { float xmin, xmax, ymin, ymax; };
const Frame home = { -6, 6, -6, 6 }; // what every formula is made for

// The kinds of patterns. The first six are as old as the program; since generation 2 a kind only says
// what the main pattern of a scene is made of, or in which space it lies, and everything else is free.
enum class Kind { Waves, Mirror, Kaleidoscope, Spirals, Older, Grids, Cells, Tiles, Shapes, Flow, Weave };
const int kindCount = 11, firstKindCount = 6;
const char* const kindNames[kindCount] = { "waves", "mirror", "kaleidoscope", "spirals", "older", "grids", "cells", "tiles", "shapes", "flow", "weave" };

// A field in a space, drawn in one of several ways. Its level is 0..1.
class Layer
{
public:
  enum Drawing { Fades, Steps, Lines, Hatching, Dots, Relief, Paper, Drawings };
private:
  Space space;
  unique_ptr<Field> field;
  Kind content;                // of the field
  float zoom = 1;              // how much finer the field is than it was made; only exploration changes it
  Equalizer levels;
  smooth::Levels curve;        // instead, for a smooth field
  Drawing drawing;
  float density, evenness;
  float spread = 1;            // of the values of the field
  int count;                   // of steps or lines
  float width, screenX, screenY, contrast;
  enum { Straight, Wavy, Round } screen;
  bool reversed;

  // the finest detail turns to a plain tone before it turns to noise
  float Calm(float value, float pace, float pixel) const
  {
    value = .5f + (value - .5f) * (1 - smoothstep(34, 70, density * pace));
    // seen from far away, before its waves are as fine as the pixels
    return pixel > 0 ? .5f + (value - .5f) * (1 - smoothstep(.25f, .6f, density / 12 * pace * pixel)) : value;
  }

  float Raw(float x, float y, float pixel) const
  {
    return At(space(x, y), pixel);
  }
  float At(const Point& p, float pixel) const
  {
    return pixel > 0 ? field->Sharp(p.x * zoom, p.y * zoom, pixel * p.pace * zoom) : field->Value(p.x * zoom, p.y * zoom);
  }

  float Plain(float x, float y, float pixel, float* pace = nullptr) const
  {
    const Point p = space(x, y);
    if (pace) *pace = p.pace;
    const float value = At(p, pixel);
    return Calm(field->IsSmooth() ? curve(value) : levels(value, evenness), p.pace, pixel);
  }

  // steps with clear edges; each is a little lighter towards the next one
  float Stepped(float level) const
  {
    const float t = level * count, step = std::min(count - 1.f, floorf(t));
    return (step + .22f * (t - step - .5f)) / (count - 1);
  }

  void PickDrawing()
  {
    const int roll = randint(100);
    drawing = roll < 30 ? Fades : roll < 49 ? Steps : roll < 63 ? Lines : roll < 67 ? Hatching : roll < 71 ? Dots : roll < 86 ? Relief : Paper;
  }

public:
  bool valid = false;

  Layer(Space space, unique_ptr<Field> field, Kind content, float density, bool finest)
    : space(std::move(space)), field(std::move(field)), content(content), density(density)
  {
    evenness = randrange(.4f, 1);
    PickDrawing();
    if (!finest && (drawing == Hatching || drawing == Dots)) drawing = Steps; // a screen shows only a coarse pattern
    count = 2 + randint(randint(2) ? 2 : 5);
    width = randrange(.025f, .07f);
    const float angle = randrange(0, pi);
    const float pace = 2 * pi * randrange(24, 46) / 12;
    screenX = pace * cosf(angle);
    screenY = pace * sinf(angle);
    screen = (decltype(screen))randint(3);
    contrast = randrange(.6f, 1.6f);
    reversed = randint(2) == 0;
  }

  void Fit()
  {
    const int n = 96;
    vector<float> sample;
    sample.reserve(n * n);
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i)
      {
        sample.push_back(Raw(home.xmin + 12 * (i + .5f) / n, home.ymin + 12 * (j + .5f) / n, 0));
      }
    double sum = 0, square = 0;
    for (float v : sample)
    {
      sum += v;
      square += (double)v * v;
    }
    sum /= sample.size();
    spread = (float)sqrt(std::max(1e-12, square / sample.size() - sum * sum));
    valid = field->IsSmooth() ? curve.Fit(std::move(sample), evenness) : levels.Fit(std::move(sample));
  }

  // pixel: the size of the pixels of the image; 0: as fine as it gets, as up to generation 2
  float Level(float x, float y, float pixel) const
  {
    float pace;
    const float level = Plain(x, y, pixel, &pace);
    float value = level;
    switch (drawing)
    {
    case Steps: value = Calm(Stepped(level), pace, pixel); break;
    case Lines: // of the same width everywhere, on a ground that changes a little
      {
        const float h = .012f;
        const float slope = hypotf(Plain(x + h, y, pixel) - level, Plain(x, y + h, pixel) - level) / h + 1e-4f;
        const float t = level * count, away = fabsf(t - floorf(t) - .5f) / (count * slope);
        value = .12f + .25f * level + .7f * (1 - smoothstep(width * .7f, width * 1.4f, away)) * (1 - smoothstep(34, 60, density * pace));
        break;
      }
    case Hatching: // a line that is thick where the pattern is dark
      {
        const float along = screenX * x + screenY * y, across = screenX * y - screenY * x;
        // the round ones have their centre outside the image
        const float turn = screen == Straight ? along : screen == Wavy ? along + 5 * sinf(across / 14) : hypotf(along + 9 * hypotf(screenX, screenY), across);
        value = smoothstep(-.18f, .18f, sinf(turn) - 1.9f * (level - .5f));
        break;
      }
    case Dots:
      value = smoothstep(-.18f, .18f, sinf(screenX * x + screenY * y) * sinf(screenX * y - screenY * x) - 1.5f * (level - .5f));
      break;
    case Relief: // lit from one side
      {
        // the slope of the field itself, because that of the levels is not smooth
        const float h = .02f, s = contrast * (1 - smoothstep(34, 70, density * pace)) / (h * density * spread), here = Raw(x, y, pixel);
        const float a = s * (Raw(x + h, y, pixel) - here), b = s * (Raw(x, y + h, pixel) - here);
        value = .5f + .42f * (.6f * a + .8f * b) / sqrtf(1 + a*a + b*b) + .4f * (level - .5f);
        break;
      }
    case Paper: // sheets that lie on each other and throw a shadow
      {
        const float reach = std::min(.3f, 1.4f / density);
        const float mine = floorf(level * count), other = floorf(Plain(x - .6f * reach, y - .8f * reach, pixel) * count);
        const float near = floorf(Plain(x - .3f * reach, y - .4f * reach, pixel) * count);
        value = Calm((mine + .5f) / count, pace, pixel) * (1 - .22f * (other > mine) - .22f * (near > mine));
        break;
      }
    default: break;
    }
    value = std::max(0.f, std::min(1.f, value));
    return reversed ? 1 - value : value;
  }

  void Vary(float amount)
  {
    space.Vary(amount);
    field->Vary(amount);
    if (chance(.12f * amount)) PickDrawing();
    if (chance(.2f * amount)) count = std::max(2, count + (randint(2) ? 1 : -1));
    evenness = std::max(.2f, std::min(1.f, evenness + drift(.4f * amount)));
    width *= stretch(.5f * amount);
    contrast *= stretch(.5f * amount);
  }

  // The rest is for exploration, see Scene::Explore.
  void Redraw()
  {
    const Drawing before = drawing;
    while (drawing == before || (density >= 9 && (drawing == Hatching || drawing == Dots))) PickDrawing();
    if (randint(3) == 0) reversed = !reversed;
  }
  void Refine(float factor) // above 1: finer
  {
    factor = std::max(3.f, std::min(24.f, density * factor)) / density;
    zoom *= factor;
    density *= factor;
  }
  void Replace(Space other)
  {
    space = std::move(other);
    const float most = space.Has(Space::Floor) ? 7.f : space.Has(Space::Poles) ? 12.f : 24.f; // as in Scene::MakeLayer
    if (density > most) Refine(most / density);
  }
  void Replace(unique_ptr<Field> other, Kind kind) // made for the density of this layer
  {
    field = std::move(other);
    content = kind;
    zoom = 1;
  }
  bool Regrow(int depth) { return field->Regrow(depth); }

  Kind Content() const { return content; }
  Drawing How() const { return drawing; }
  float Density() const { return density; }
  void Describe(vector<float>& look) const { field->Describe(look); }
  const Space& Where() const { return space; }

  void Print(ostream& os) const
  {
    static const char* const names[] = { "fades", "steps", "lines", "hatching", "dots", "relief", "paper" };
    space.Print(os);
    field->Print(os);
    os << " in " << names[drawing] << " (" << density << ")";
  }
};

// Up to three layers and how they share the image.
class Scene
{
public:
  enum Arrangement { AllOver, Halves, Bands, Patches, Blocks, Rings, Sectors, Figure, Group, Overlay, Arrangements };
private:
  // how a part of the image shows a layer
  struct Side
  {
    int layer;
    float x, y, turn, zoom;  // where in the layer it looks
    float low, high;         // the range of tones
  };
  // where a point is: in which part, which one is next to it, and how far away that is
  struct Place { int part, next; float edge; };

  Kind kind;
  int depth;
  int generation;            // from the third on, older formulas are those of Vocabulary.h
  Arrangement arrangement;
  vector<Layer> layers;
  vector<Side> sides;
  bool scattered;            // each part shows another piece of its layer
  enum { Soft, Clear, Outlined, Shadowed, Borders };
  int border, outline, corners;
  float softness, tone;
  float centreX[5], centreY[5], size[5], turn, amount, period, hole, threshold;
  uint32_t seed;
  Ripples ripples;

  const Side& SideOf(int part) const { return sides[part < (int)sides.size() ? std::max(0, part) : hashed(part, 0, seed) % sides.size()]; }

  float LevelOf(int part, float x, float y, float pixel) const
  {
    const Side& s = SideOf(part);
    float turned = s.turn, shiftX = s.x, shiftY = s.y;
    if (scattered)
    {
      const uint32_t h = hashed(part, 1, seed);
      turned += pi / 4 * (h & 7);
      shiftX += 5 * (share(h >> 4) - .5f);
      shiftY += 5 * (share(h * 0x9E3779B1u >> 5) - .5f);
    }
    const float c = s.zoom * cosf(turned), n = s.zoom * sinf(turned);
    const float level = layers[s.layer].Level(c * x - n * y + shiftX, n * x + c * y + shiftY, pixel * s.zoom);
    return s.low + (s.high - s.low) * level;
  }

  // the distance to the border of a shape; negative inside
  float Outline(int i, float x, float y) const
  {
    const float dx = x - centreX[i], dy = y - centreY[i], r = hypotf(dx, dy), t = atan2f(dy, dx) + turn;
    float d;
    switch (outline)
    {
    case 0: d = r - size[i]; break;                                                                                // disc
    case 1: d = fabsf(r - size[i] * (1 + hole) / 2) - size[i] * (1 - hole) / 2; break;                                // ring
    case 2: { const float w = 2 * pi / corners; d = r * cosf(t - w * roundf(t / w)) - .85f * size[i]; break; }     // polygon
    case 3: d = (r - size[i] * (.8f + .22f * cosf(corners * t))) * .8f; break;                                        // flower
    case 4: d = (r - size[i] * (1 + .25f * ripples(cosf(t) * 2 + 5 * i, sinf(t) * 2))) * .8f; break;                  // blob
    case 5: d = std::max(r - size[i], .75f * size[i] - hypotf(dx - .5f * size[i], dy - .3f * size[i])); break;         // crescent
    default: { const float c = cosf(turn), n = sinf(turn); d = std::max(fabsf(c*dx + n*dy) / 1.6f, fabsf(c*dy - n*dx)) - .6f * size[i]; } // box
    }
    return d;
  }

  Place Find(float x, float y) const
  {
    const float c = cosf(turn), n = sinf(turn);
    const float wavy = amount > 0 ? amount * ripples(x, y) : 0;
    const float along = c * x + n * y + wavy, dx = x - centreX[0], dy = y - centreY[0];
    float t;
    switch (arrangement)
    {
    case Halves: t = along - threshold; return { t > 0, t <= 0, fabsf(t) };
    case Bands:
      t = along / period + 40;
      break;
    case Rings:
      t = std::max(0.f, (hypotf(dx, dy) + wavy) / period);
      if (t < .5f) return { 0, 1, (1 - t) * period }; // the innermost has only one neighbour
      break;
    case Sectors:
      {
        const float r = hypotf(dx, dy), wedge = 2 * pi / corners;
        float a = atan2f(dy, dx) + turn;
        a = (a - 2 * pi * floorf(a / (2 * pi))) / wedge;
        const int part = std::min(corners - 1, (int)a);
        const float f = a - part;
        return { part & 1, 1 - (part & 1), std::min(f, 1 - f) * wedge * r };
      }
    case Blocks:
      {
        const float a = along / period + 40, b = (c * y - n * x) / (period * hole * 2) + 40;
        const int i = (int)floorf(a), j = (int)floorf(b);
        const float fa = a - i, fb = b - j;
        const float ea = std::min(fa, 1 - fa) * period, eb = std::min(fb, 1 - fb) * period * hole * 2;
        const int ni = ea < eb ? (fa < .5f ? i - 1 : i + 1) : i, nj = ea < eb ? j : fb < .5f ? j - 1 : j + 1;
        return { Name(i, j), Name(ni, nj), std::min(ea, eb) };
      }
    case Patches:
      {
        const float u = (x + wavy) / period + 40, v = (y - wavy) / period + 40;
        const int i0 = (int)floorf(u), j0 = (int)floorf(v);
        float first = 1e9f, second = 1e9f;
        Place p = { 0, 0, 0 };
        for (int j = j0 - 1; j <= j0 + 1; ++j)
          for (int i = i0 - 1; i <= i0 + 1; ++i)
          {
            const uint32_t h = hashed(i, j, seed);
            const float d = hypotf(u - i - .5f - .7f * (share(h) - .5f), v - j - .5f - .7f * (share(h * 0x9E3779B1u >> 4) - .5f));
            if (d < first) { second = first; p.next = p.part; first = d; p.part = Name(i, j); }
            else if (d < second) { second = d; p.next = Name(i, j); }
          }
        p.edge = .5f * (second - first) * period;
        return p;
      }
    case Figure: t = Outline(0, x, y); return { t < 0, t >= 0, fabsf(t) };
    case Group:
      {
        // several shapes; where two of them overlap, the ground shows again
        float nearest = 1e9f;
        int inside = 0;
        for (int i = 0; i < 5; ++i)
        {
          const float d = Outline(i, x, y);
          inside += d < 0;
          nearest = std::min(nearest, fabsf(d));
        }
        return { inside & 1, 1 - (inside & 1), nearest };
      }
    default: return { 0, 0, 1e9f };
    }
    const int part = (int)floorf(t);
    const float f = t - part;
    const int other = f < .5f ? part - 1 : part + 1;
    const int all = (int)sides.size();
    return { (part + 40 * all) % all, (other + 40 * all) % all, std::min(f, 1 - f) * period };
  }

  // parts of an endless number: beyond the sides, so that each gets a side by chance
  int Name(int i, int j) const { return (int)(hashed(i, j, seed) >> 8) + 16; }

  void Outlines()
  {
    outline = randint(7);
    corners = 3 + randint(6);
    hole = randrange(.35f, .7f);
  }

  void PickArrangement()
  {
    const int roll = randint(100);
    arrangement = roll < 26 ? AllOver : roll < 34 ? Halves : roll < 43 ? Bands : roll < 51 ? Patches : roll < 58 ? Blocks : roll < 63 ? Rings
      : roll < 68 ? Sectors : roll < 82 ? Figure : roll < 90 ? Group : Overlay;
  }

  // how the tones of the i-th part differ from those of the others
  static void Contrast(Side& s, int i, int contrast)
  {
    if (contrast == 1) { s.low = i & 1 ? .38f : 0; s.high = i & 1 ? 1 : .62f; }                  // dark and light
    if (contrast == 2 && i == 0) { s.low = randrange(0, .6f); s.high = s.low + randrange(.25f, .4f); } // a quiet part
    if (contrast == 3 && i & 1) { s.low = 1; s.high = 0; }                                      // the opposite
  }

  // Everything that depends on the arrangement. The first layer is there already; layers that are
  // left from another arrangement are used again.
  void Arrange(float density)
  {
    // the other layers may be of any kind, and are clearly finer or coarser
    const int more = arrangement == AllOver ? 0 : arrangement == Overlay ? 1 : randint(3) ? 1 : arrangement == Patches || arrangement == Bands ? 2 : 0;
    if ((int)layers.size() > more + 1) layers.erase(layers.begin() + more + 1, layers.end());
    for (int i = (int)layers.size() - 1; i < more; ++i)
    {
      const float ratio = randrange(1.7f, 3.5f);
      const float other = density > 9 || (density > 6 && randint(2)) ? density / ratio : density * ratio;
      layers.push_back(MakeLayer(randint(4) ? AnyKind() : kind, other, depth, generation));
    }

    // how the parts differ
    sides.clear();
    const int parts = arrangement == AllOver || arrangement == Overlay ? (int)layers.size() : std::max(2, (int)layers.size());
    const int contrast = randint(4);
    for (int i = 0; i < parts; ++i)
    {
      Side s = { i % (int)layers.size(), 0, 0, 0, 1, 0, 1 };
      if (i >= (int)layers.size()) // the same layer once more, seen in another way
      {
        s.turn = randint(2) ? pi / 2 * (1 + randint(3)) : randrange(0, 2 * pi);
        s.x = 4 * randfloat2();
        s.y = 4 * randfloat2();
        if (randint(2)) s.zoom = randint(2) ? randrange(1.5f, 2.2f) : randrange(.45f, .7f);
      }
      Contrast(s, i, contrast);
      sides.push_back(s);
    }
    if (arrangement == AllOver && randint(3) == 0) // lighter or darker as a whole
    {
      if (randint(3)) sides[0].low = randrange(.15f, .35f);
      else sides[0].high = randrange(.7f, .85f);
    }

    scattered = (arrangement == Patches || arrangement == Blocks) && randint(4) != 0;
    border = randint(6) || arrangement == Group || arrangement == Figure || arrangement == Rings ? 1 + randint(Borders - 1) : Soft;
    softness = border == Soft ? randrange(.4f, 1.4f) : border == Clear ? .03f : randrange(.05f, .14f);
    tone = randint(2) ? .97f : .03f;
    turn = randint(3) ? randrange(0, 2 * pi) : pi / 2 * randint(4);
    seed = rng()();
    const float waviness = randrange(.2f, .8f);
    amount = randint(2) ? 0 : waviness;
    ripples = Ripples(3, randrange(6, 11));
    period = arrangement == Rings ? randrange(1.2f, 3.2f) : arrangement == Bands ? randrange(1.5f, 4.5f) : arrangement == Blocks ? randrange(1.5f, 4) : randrange(2.8f, 5);
    threshold = arrangement == Overlay ? randrange(.45f, .68f) : 2.2f * randfloat2();
    Outlines();
    if (arrangement == Sectors) corners = 2 * (1 + randint(7));
    if (arrangement == Blocks && randint(2)) hole = .5f;
    const bool many = arrangement == Group;
    for (int i = 0; i < 5; ++i)
    {
      centreX[i] = (many ? 5.5f : 2.8f) * randfloat2();
      centreY[i] = (many ? 5.5f : 2.8f) * randfloat2();
      size[i] = many ? randrange(1.2f, 3.6f) : randrange(2.6f, 4.8f);
    }
    if (arrangement == Rings && randint(2)) // arcs
    {
      const float away = randrange(7, 14), angle = randrange(0, 2 * pi);
      centreX[0] = away * cosf(angle);
      centreY[0] = away * sinf(angle);
    }
  }

  // light and dark shared out in another way
  void Retone()
  {
    const int contrast = randint(4);
    for (int i = 0; i < (int)sides.size(); ++i)
    {
      Side& s = sides[i];
      const bool wasFull = s.low == 0 && s.high == 1;
      s.low = 0;
      s.high = 1;
      if (sides.size() > 1) Contrast(s, i, contrast);
      else if (wasFull) // the only part: the opposite, or lighter or darker as a whole
      {
        if (contrast < 2) std::swap(s.low, s.high);
        else if (contrast == 2) s.low = randrange(.15f, .35f);
        else s.high = randrange(.65f, .85f);
      }
    }
  }

public:
  Scene(Kind kind, int depth, int generation) : kind(kind), depth(depth), generation(generation)
  {
    PickArrangement();
    const float density = 3.5f * powf(6.5f, randfloat());
    layers.push_back(MakeLayer(kind, density, depth, generation));
    Arrange(density);
    Fit();
  }

  // the newer kinds are clearer beside others than the older formulas are, and weaves are much alike
  static Kind AnyKind()
  {
    const int roll = randint(100);
    return roll < 20 ? Kind::Waves : roll < 27 ? Kind::Mirror : roll < 32 ? Kind::Kaleidoscope : roll < 37 ? Kind::Spirals : roll < 42 ? Kind::Older
      : roll < 50 ? Kind::Grids : roll < 63 ? Kind::Cells : roll < 75 ? Kind::Tiles : roll < 85 ? Kind::Shapes : roll < 97 ? Kind::Flow : Kind::Weave;
  }

  static unique_ptr<Field> MakeField(Kind kind, float density, int depth, int generation)
  {
    switch (kind)
    {
    case Kind::Waves: return unique_ptr<Field>(new fields::Formula(density, depth));
    case Kind::Older:
      if (generation > 2) return unique_ptr<Field>(new fields::Spoken(density, depth, generation));
      return unique_ptr<Field>(new fields::Sheet(sheets::Older, density, std::min(depth, 4 + randint(3))));
    case Kind::Grids: // cells that change slowly along the image, or plain rows of something
      {
        const int roll = randint(100);
        if (roll < 40) return unique_ptr<Field>(new fields::Sheet(sheets::Grids, density, depth));
        if (roll < 70) return unique_ptr<Field>(new fields::Cells(density, true));
        return unique_ptr<Field>(new fields::Tiles(density, true));
      }
    case Kind::Cells: return unique_ptr<Field>(new fields::Cells(density));
    case Kind::Tiles: return unique_ptr<Field>(new fields::Tiles(density));
    case Kind::Shapes: return unique_ptr<Field>(new fields::Shapes(density));
    case Kind::Flow: return unique_ptr<Field>(new fields::Flow(density));
    case Kind::Weave: return unique_ptr<Field>(new fields::Weave(density));
    default: return unique_ptr<Field>(new fields::Sheet((sheets::Kind)((int)kind - 1), density, std::min(depth, 4 + randint(3))));
    }
  }

  static bool IsSpace(Kind kind) { return kind == Kind::Mirror || kind == Kind::Kaleidoscope || kind == Kind::Spirals; }

  static Space MakeSpace(Kind kind)
  {
    Space space;
    const int bends = randint(kind == Kind::Grids || kind == Kind::Weave ? 70 : 100); // these are plain without
    // seen from above, from the side, through a lens ...
    if (bends < 45)
    {
      const Space::Type types[] = { Space::Lens, Space::Floor, Space::Growth, Space::Growth, Space::Bend, Space::Bend, Space::Swirl, Space::Poles };
      const Space::Type type = types[randint(8)];
      if (type != Space::Poles || kind != Kind::Spirals) space.Add(type);
    }
    if (IsSpace(kind)) space.Add(kind == Kind::Mirror ? Space::Tiles : kind == Kind::Kaleidoscope ? Space::Wedges : Space::Poles);
    else if (randint(8) == 0) space.Add(randint(2) ? Space::Tiles : Space::Wedges);
    return space;
  }

  static Layer MakeLayer(Kind kind, float density, int depth, int generation)
  {
    Space space = MakeSpace(kind);
    const Kind content = IsSpace(kind) ? AnyKind() : kind; // anything can be drawn in the kinds that are spaces
    // where a space gets finer towards a point or a line, a fine pattern would leave a blank there
    if (space.Has(Space::Floor)) density = std::min(density, randrange(4, 7));
    if (space.Has(Space::Poles)) density = std::min(density, randrange(5, 12));
    unique_ptr<Field> field = MakeField(content, density, depth, generation);
    return Layer(std::move(space), std::move(field), content, density, density < 9);
  }

  bool Fit()
  {
    for (Layer& l : layers) l.Fit();
    return Valid();
  }
  bool Valid() const
  {
    for (const Layer& l : layers)
      if (!l.valid) return false;
    return true;
  }

  void Color(const ColoringAlgorithm& coloring, float accent, float x, float y, float pixel, float& r, float& g, float& b) const
  {
    if (arrangement == Overlay)
    {
      // the upper layer is cut out along its own pattern
      const float upper = layers[1].Level(x, y, pixel), cover = smoothstep(threshold - .04f, threshold + .04f, upper);
      const float below = LevelOf(0, x, y, pixel);
      const Side& s = sides[1];
      const float above = s.low + (s.high - s.low) * std::max(0.f, (upper - threshold) / (1 - threshold));
      float shadow = 1;
      if (border == Shadowed && cover < 1) shadow = 1 - .5f * smoothstep(threshold - .1f, threshold + .1f, layers[1].Level(x - .12f, y - .16f, pixel));
      Mix(coloring, accent, below, above, cover, shadow, r, g, b);
      return;
    }
    const Place place = Find(x, y);
    float level = LevelOf(place.part, x, y, pixel);
    if (place.edge > softness * 1.5f && border != Shadowed)
    {
      coloring.Value(level, accent, r, g, b);
      return;
    }
    if (border == Soft || border == Clear)
      Mix(coloring, accent, level, LevelOf(place.next, x, y, pixel), .5f * (1 - smoothstep(0, softness, place.edge)), 1, r, g, b);
    else if (border == Outlined)
      Mix(coloring, accent, level, tone, 1 - smoothstep(softness * .8f, softness * 1.2f, place.edge), 1, r, g, b);
    else
    {
      // the part with the higher number lies on top
      float shadow = 1;
      if (place.next > place.part) shadow = 1 - .55f * (1 - smoothstep(0, softness * 5, place.edge));
      coloring.Value(level, accent, r, g, b);
      r *= shadow;
      g *= shadow;
      b *= shadow;
    }
  }

  static void Mix(const ColoringAlgorithm& coloring, float accent, float one, float two, float share, float light, float& r, float& g, float& b)
  {
    coloring.Value(one, accent, r, g, b);
    float r2 = r, g2 = g, b2 = b;
    if (share > 0) coloring.Value(two, accent, r2, g2, b2);
    r = light * r + (r2 - light * r) * share;
    g = light * g + (g2 - light * g) * share;
    b = light * b + (b2 - light * b) * share;
  }

  void Vary(float amount)
  {
    for (Layer& l : layers) l.Vary(amount);
    for (Side& s : sides)
    {
      s.x += drift(amount);
      s.y += drift(amount);
      s.turn += drift(.5f * amount);
      s.low = std::max(0.f, std::min(1.f, s.low + drift(.3f * amount)));
      s.high = std::max(0.f, std::min(1.f, s.high + drift(.3f * amount)));
    }
    turn += drift(amount);
    if (this->amount > 0) this->amount *= stretch(amount);
    period *= stretch(.5f * amount);
    threshold += drift(arrangement == Overlay ? .1f * amount : 1.5f * amount);
    hole = std::max(.2f, std::min(.8f, hole + drift(.3f * amount)));
    for (int i = 0; i < 5; ++i)
    {
      centreX[i] += drift(2 * amount);
      centreY[i] += drift(2 * amount);
      size[i] *= stretch(.5f * amount);
    }
    if (chance(.2f * amount)) border = randint(Borders);
    if (arrangement != Sectors && chance(.2f * amount)) outline = randint(7);
    if (arrangement != Sectors && chance(.3f * amount)) corners = 3 + randint(6);
    ripples.Vary(amount);
  }

  // A larger step away than Vary: the numbers change, and some of the choices that made the scene are
  // made again. The rest stays, so that the picture can still be recognised. Fit has to follow.
  void Explore(float amount)
  {
    Vary(std::min(.7f, 1.5f * amount));
    // the first choices change a picture less than the last ones
    const int choices = amount < .15f ? 3 : amount < .4f ? 6 : 7;
    const int count = amount < .15f ? chance(.7f) : 1 + chance(amount) + chance(amount);
    for (int i = 0; i < count; ++i)
    {
      Layer& layer = layers[randint((int)layers.size())];
      switch (randint(choices))
      {
      case 0: layer.Redraw(); break;
      case 1: Retone(); break;
      case 2: layer.Refine(randint(2) ? randrange(1.2f, 1.3f + amount) : 1 / randrange(1.2f, 1.3f + amount)); break;
      case 3: layer.Replace(MakeSpace(&layer == &layers[0] ? kind : layer.Content())); break;
      case 4:
        if (!layer.Regrow(depth)) layer.Replace(MakeField(layer.Content(), layer.Density(), depth, generation), layer.Content());
        break;
      case 5:
        {
          const Arrangement before = arrangement;
          while (arrangement == before) PickArrangement();
          Arrange(layers[0].Density());
          break;
        }
      default:
        {
          const Kind other = AnyKind();
          layer.Replace(MakeField(other, layer.Density(), depth, generation), other);
        }
      }
    }
  }

  // what kind of scene it is, to compare it with others
  void Describe(vector<float>& look) const
  {
    for (int i = 0; i < Arrangements; ++i) look.push_back(arrangement == i ? .45f : 0);
    for (int i = 0; i < Layer::Drawings; ++i) look.push_back(layers[0].How() == i ? .45f : 0);
    look.push_back(.35f * logf(layers[0].Density()));
    for (Space::Type type : { Space::Tiles, Space::Wedges, Space::Poles, Space::Floor, Space::Growth }) look.push_back(layers[0].Where().Has(type) ? .4f : 0);
    if (generation < 3) return;
    // which functions its older formula is made of: with none in common, two of them differ about as much as two arrangements
    const smooth::PoolSize pool = smooth::poolOf(generation);
    vector<float> functions(pool.count[0] + pool.count[1] + pool.count[2]);
    layers[0].Describe(functions);
    for (float f : functions) look.push_back(1.2f * f);
  }

  void Print(ostream& os) const
  {
    static const char* const names[] = { "all over", "halves", "bands", "patches", "blocks", "rings", "sectors", "figure", "group", "overlay" };
    os << names[arrangement];
    for (const Layer& l : layers) l.Print(os << "; ");
  }
};
