#pragma once

#include "Random.h"
#include "functions.h"

// The directions and centres that the parts of one formula share, so that they line up.
struct Layout
{
  float direction[3];
  float centreX[2], centreY[2];
};

// A random formula: a tree that turns a point into a wave (see functions.h).
class RandomFunction
{
public:
  enum Type { Axis, Rings, Spokes, Phases, Bend, Shape, Waves, Contours, Blend, Echo, Fold };
  typedef shared_ptr<RandomFunction> Part;

  Type type;
  int index = 0;                    // into the pool of functions, or the number of echoes or folds
  float pace;                       // the most it changes over a unit of distance, roughly
  float phase = 0, amount = 0;      // what these and x, y mean depends on the type
  float x = 0, y = 0;
  Part part[3];

  // The parts made so far can be used again, which gives a formula more order.
  struct Maker
  {
    Layout layout;
    vector<Part> made;
    bool symmetric = false; // once is enough

    // folding the angle around a centre would leave a cut, so not every place can have spokes
    Part Leaf(float pace, bool spokes)
    {
      int roll = randint(spokes ? 100 : 84);
      auto f = make_shared<RandomFunction>(roll < 68 ? Axis : roll < 84 ? Rings : Spokes, pace);
      int centre = randint(3) / 2;
      f->x = layout.centreX[centre];
      f->y = layout.centreY[centre];
      f->phase = randrange(0, 6.2832f);
      f->amount = pace * (randint(2) ? 1 : randrange(.8f, 1.2f)); // nearly equal waves interfere
      if (f->type == Axis)
      {
        float angle = layout.direction[randint(3)] + (randint(3) ? 0 : .25f * randfloat2());
        f->x = cosf(angle);
        f->y = sinf(angle);
      }
      else if (f->type == Spokes) // whole numbers only, or there is a seam
        f->amount = (randint(2) ? 1 : -1) * std::max(1.f, roundf(pace * randrange(.6f, 2.2f)));
      return f;
    }

    Part Phase(int depth, float pace, bool spokes = true)
    {
      int roll = randint(100);
      if (depth < 1 || roll < 35) return Leaf(pace, spokes);
      auto f = make_shared<RandomFunction>(roll < 65 ? Bend : Phases, pace);
      if (f->type == Phases)
      {
        f->index = randint(sizeof(phaseCombinations) / sizeof(phaseCombinations[0]));
        spokes = spokes && f->index < 2; // the sums
      }
      f->part[0] = Phase(depth - 1, pace * .7f, spokes);
      if (f->type == Bend)
      {
        float slower = pace * randrange(.12f, .5f);
        f->part[1] = Wave(depth - 1, slower);
        f->amount = randrange(.25f, .9f) * pace / slower;
      }
      else
        f->part[1] = Phase(depth - 1, pace * .7f, spokes);
      return f;
    }

    Part Wave(int depth, float pace)
    {
      int roll = randint(100);
      if (depth > 0 && roll < 10)
        for (const Part& p : made)
          if (p->pace < pace * 1.5f && p->pace > pace * .67f) return p;
      if (depth > 0 && roll >= 88 && symmetric) roll = 50;

      auto f = make_shared<RandomFunction>(depth < 1 || roll < 32 ? Shape : roll < 65 ? Waves : roll < 79 ? Contours : roll < 88 ? Blend : roll < 95 ? Echo : Fold, pace);
      switch (f->type)
      {
      case Shape:
        f->part[0] = Phase(depth - 1, pace);
        f->index = randint(sizeof(waveFunctions) / sizeof(waveFunctions[0]));
        break;
      case Waves:
        f->part[0] = Wave(depth - 1, pace);
        f->part[1] = Wave(depth - 1, randint(2) ? pace : pace * randrange(.2f, .6f));
        f->index = randint(sizeof(waveCombinations) / sizeof(waveCombinations[0]));
        break;
      case Contours:
        f->amount = randrange(2.5f, 7);
        f->phase = randrange(0, 6.2832f);
        f->part[0] = Wave(depth - 1, pace * 1.7f / f->amount);
        break;
      case Blend:
        f->part[0] = Wave(depth - 1, pace);
        f->part[1] = Wave(depth - 1, pace);
        f->part[2] = Wave(depth - 1, pace * randrange(.12f, .3f));
        f->amount = randrange(1.5f, 6); // from a slow change to a clear border
        break;
      case Fold: // mirrored, as in a kaleidoscope
        symmetric = true;
        f->index = 1 + randint(6);
        f->phase = layout.direction[0];
        f->x = layout.centreX[0];
        f->y = layout.centreY[0];
        f->part[0] = Wave(depth - 1, pace);
        break;
      default: // the same part several times, turned: a little for interference, or by an even share of the circle
        symmetric = true;
        f->index = randint(2) ? 2 : 3 + randint(4);
        f->amount = f->index == 2 ? randrange(.08f, .3f) : 6.2832f / f->index;
        f->x = layout.centreX[0];
        f->y = layout.centreY[0];
        f->part[0] = Wave(depth - 1, pace);
      }
      made.push_back(f);
      return f;
    }
  };

  RandomFunction(Type type, float pace) : type(type), pace(pace) {}

  float Eval(float px, float py) const
  {
    switch (type)
    {
    case Axis: return amount * (x * px + y * py) + phase;
    case Rings: return amount * hypotf(px - x, py - y) + phase;
    case Spokes: return amount * atan2f(py - y, px - x) + phase;
    case Phases: return phaseCombinations[index](part[0]->Eval(px, py), part[1]->Eval(px, py));
    case Bend: return part[0]->Eval(px, py) + amount * part[1]->Eval(px, py);
    case Shape: return waveFunctions[index](part[0]->Eval(px, py));
    case Waves: return waveCombinations[index](part[0]->Eval(px, py), part[1]->Eval(px, py));
    case Contours: return sinf(amount * part[0]->Eval(px, py) + phase);
    case Blend:
      {
        float share = .5f + .5f * tanhf(amount * part[2]->Eval(px, py));
        return (1 - share) * part[0]->Eval(px, py) + share * part[1]->Eval(px, py);
      }
    case Fold:
      {
        float wedge = 3.1416f / index, angle = atan2f(py - y, px - x) - phase, distance = hypotf(px - x, py - y);
        angle = phase + fabsf(angle - 2 * wedge * roundf(angle / (2 * wedge)));
        return part[0]->Eval(x + distance * cosf(angle), y + distance * sinf(angle));
      }
    default:
      {
        float sum = 0;
        for (int i = 0; i < index; ++i)
        {
          float c = cosf(amount * i), s = sinf(amount * i), dx = px - x, dy = py - y;
          sum += part[0]->Eval(x + c * dx - s * dy, y + s * dx + c * dy);
        }
        return sum / sqrtf((float)index);
      }
    }
  }

  // What a variation has done so far. Parts that shared a direction, a centre or a whole
  // part go on sharing it, or the formula would lose its order.
  struct Changes
  {
    set<RandomFunction*> done;
    map<pair<float, float>, pair<float, float>> moved;
  };

  // Changes the numbers a little, and now and then a function. amount: 0 (nothing) to about 1.
  void Vary(float amount, Changes& changes)
  {
    if (!changes.done.insert(this).second) return;
    const pair<float, float> place(x, y);
    if (type == Axis && !changes.moved.count(place))
    {
      const float angle = atan2f(y, x) + drift(.5f * amount);
      changes.moved[place] = { cosf(angle), sinf(angle) };
    }
    if ((type == Rings || type == Spokes || type == Echo || type == Fold) && !changes.moved.count(place))
      changes.moved[place] = { x + drift(3 * amount), y + drift(3 * amount) };
    if (changes.moved.count(place))
    {
      x = changes.moved[place].first;
      y = changes.moved[place].second;
    }

    switch (type)
    {
    case Spokes: // whole numbers only
      if (chance(.4f * amount))
      {
        const float more = this->amount + (randint(2) ? 1 : -1);
        if (more != 0) this->amount = more;
      }
      break;
    case Echo:
      if (index == 2) this->amount *= stretch(amount);
      else if (chance(.3f * amount))
      {
        index = 3 + randint(4);
        this->amount = 6.2832f / index;
      }
      break;
    case Fold:
      if (chance(.3f * amount)) index = 1 + randint(6);
      break;
    case Shape:
      if (chance(.3f * amount)) index = randint(sizeof(waveFunctions) / sizeof(waveFunctions[0]));
      break;
    case Waves:
      if (chance(.3f * amount)) index = randint(sizeof(waveCombinations) / sizeof(waveCombinations[0]));
      break;
    default:
      this->amount *= stretch(.6f * amount);
      phase += drift(3 * amount);
    }
    for (const Part& p : part)
      if (p) p->Vary(amount, changes);
  }

  // For exploration: another part grows in the place of one of the formula's, about as fine as that
  // was and along the same directions and centres.
  static void Regrow(Part& root)
  {
    vector<Part*> places;
    set<RandomFunction*> seen;
    root->Places(places, seen);
    Maker maker;
    maker.symmetric = root->Has(Echo) || root->Has(Fold);
    Layout& layout = maker.layout;
    for (int i = 0; i < 3; ++i) layout.direction[i] = randrange(0, 3.1416f);
    for (int i = 0; i < 2; ++i)
    {
      layout.centreX[i] = 6 * randfloat2();
      layout.centreY[i] = 6 * randfloat2();
    }
    int directions = 0, centres = 0;
    for (const RandomFunction* f : InOrder(root, places))
    {
      if (f->type == Axis && directions < 3) layout.direction[directions++] = atan2f(f->y, f->x);
      if ((f->type == Rings || f->type == Spokes || f->type == Echo || f->type == Fold) && centres < 2)
      {
        layout.centreX[centres] = f->x;
        layout.centreY[centres++] = f->y;
      }
    }
    Part& place = places.empty() ? root : *places[randint((int)places.size())];
    // without spokes, because the part may be in a combination that folds
    place = place->type <= Bend ? maker.Phase(1 + randint(2), place->pace, false) : maker.Wave(1 + randint(3), place->pace);
  }

  bool Has(Type wanted) const
  {
    for (const Part& p : part)
      if (p && p->Has(wanted)) return true;
    return type == wanted;
  }

private:
  // where the parts are kept, each once
  void Places(vector<Part*>& places, set<RandomFunction*>& seen)
  {
    for (Part& p : part)
      if (p && seen.insert(p.get()).second)
      {
        places.push_back(&p);
        p->Places(places, seen);
      }
  }
  static vector<const RandomFunction*> InOrder(const Part& root, const vector<Part*>& places)
  {
    vector<const RandomFunction*> parts = { root.get() };
    for (const Part* p : places) parts.push_back(p->get());
    return parts;
  }

public:
  friend ostream& operator<<(ostream& os, const RandomFunction& f)
  {
    static const char* const names[] = { "axis", "rings", "spokes", "phases", "bend", "shape", "waves", "contours", "blend", "echo", "fold" };
    os << names[f.type];
    if (f.type >= Phases) os << f.index << "(";
    for (int i = 0; i < 3; ++i)
      if (f.part[i]) os << (i ? "," : "") << *f.part[i];
    return f.type >= Phases ? os << ")" : os;
  }
};
