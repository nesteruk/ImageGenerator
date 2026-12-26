#pragma once

#include "Random.h"

// The functions that the older formulas of generation 3 choose from, see Vocabulary.h.
//
// Every function takes any finite numbers and returns a finite one from -mostValue to mostValue, and its
// first derivative is continuous: no poles, no steps, no creases, nothing to clip afterwards.
// Values carry their slope along, so that a wave that has become too fine can fade out (see Function::rate).
//
// New functions go to the end of a list, and only a new generation may use them: a generation chooses
// among the first so many (see poolOf), and another number there changes all of its seeds.
namespace smooth
{
  const float mostValue = 6;

  // a value and how fast it changes along x and y
  struct Dual
  {
    float v, x, y;
    Dual(float v = 0, float x = 0, float y = 0) : v(v), x(x), y(y) {}
    float Slope2() const { return x*x + y*y; }
  };

  inline Dual chain(const Dual& u, float value, float derivative) { return { value, derivative * u.x, derivative * u.y }; }
  inline Dual operator+(const Dual& a, const Dual& b) { return { a.v + b.v, a.x + b.x, a.y + b.y }; }
  inline Dual operator-(const Dual& a, const Dual& b) { return { a.v - b.v, a.x - b.x, a.y - b.y }; }
  inline Dual operator-(const Dual& a) { return { -a.v, -a.x, -a.y }; }
  inline Dual operator*(const Dual& a, const Dual& b) { return { a.v * b.v, a.x * b.v + a.v * b.x, a.y * b.v + a.v * b.y }; }
  inline Dual operator/(const Dual& a, const Dual& b) // b must stay away from 0
  {
    const float q = a.v / b.v;
    return { q, (a.x - q * b.x) / b.v, (a.y - q * b.y) / b.v };
  }
  // Both at once, right to about 1e-6, with the polynomials of the Cephes library by Stephen L. Moshier. Formulas spend most of their time here, and this takes about a third of the time.
  inline void circle(float t, float& sine, float& cosine)
  {
    if (!(fabsf(t) < 1e5f))
    {
      sine = sinf(t);
      cosine = cosf(t);
      return;
    }
    const float turns = floorf(t * .636619772f + .5f); // quarters
    const float r = ((t - turns * 1.5703125f) - turns * 4.837512969970703125e-4f) - turns * 7.549789948768648e-8f, r2 = r * r;
    const float s = r + r * r2 * (-1.6666654611e-1f + r2 * (8.3321608736e-3f - r2 * 1.9515295891e-4f));
    const float c = 1 - .5f * r2 + r2 * r2 * (4.166664568298827e-2f + r2 * (-1.388731625493765e-3f + r2 * 2.443315711809948e-5f));
    const int quarter = (int)turns;
    sine = quarter & 1 ? c : s;
    cosine = quarter & 1 ? s : c;
    if (quarter & 2) sine = -sine;
    if ((quarter + 1) & 2) cosine = -cosine;
  }
  inline Dual sine(const Dual& u) { float s, c; circle(u.v, s, c); return chain(u, s, c); }
  inline Dual cosine(const Dual& u) { float s, c; circle(u.v, s, c); return chain(u, c, -s); }
  inline Dual tanH(const Dual& u) { const float t = tanhf(u.v); return chain(u, t, 1 - t*t); }
  inline Dual arctan(const Dual& u) { return chain(u, atanf(u.v), 1 / (1 + u.v * u.v)); }
  inline Dual exponential(const Dual& u) { const float e = expf(std::min(u.v, 40.f)); return chain(u, e, e); }
  inline Dual logarithm(const Dual& u) { return chain(u, logf(u.v), 1 / u.v); }       // of something positive
  inline Dual root(const Dual& u) { const float r = sqrtf(u.v); return chain(u, r, .5f / r); } // the same
  inline Dual arcsinh(const Dual& u) { return chain(u, asinhf(u.v), 1 / sqrtf(1 + u.v * u.v)); }
  inline Dual square(const Dual& u) { return chain(u, u.v * u.v, 2 * u.v); }

  // Almost u near 0, and never more than most. This is the soft limit used everywhere instead of clipping.
  inline Dual soft(const Dual& u, float most = mostValue)
  {
    const float t = u.v / most, r = 1 / sqrtf(1 + t*t);
    return chain(u, u.v * r, r*r*r);
  }
  // For what comes in: unchanged up to 50, which no formula exceeds, and at most 100. Without it
  // squares of huge numbers would be infinite.
  inline Dual tame(const Dual& u)
  {
    const float t = fabsf(u.v) - 50;
    if (t <= 0) return u;
    const float r = 1 / (1 + t / 50);
    return chain(u, copysignf(50 + t * r, u.v), r * r);
  }

  // a corner is rounded over about this distance
  const float rounding = .15f;
  inline Dual magnitude(const Dual& u, float e = rounding) { return root(square(u) + e * e); }
  inline Dual larger(const Dual& a, const Dual& b) { return .5f * (a + b + magnitude(a - b)); }
  inline Dual smaller(const Dual& a, const Dual& b) { return .5f * (a + b - magnitude(a - b)); }
  inline Dual length(const Dual& a, const Dual& b, float e = rounding) { return root(square(a) + square(b) + e * e); }
  inline Dual mix(const Dual& a, const Dual& b, const Dual& t) { return a + (b - a) * t; }
  inline Dual between(const Dual& u) { return .5f + .5f * tanH(u); } // 0 .. 1

  // steps of length 1 with round edges, and the saw that is left without them
  inline Dual stairs(const Dual& u)
  {
    const Dual once = u - sine(6.2832f * u) * .15f;
    return once - sine(6.2832f * once) * .12f;
  }
  inline Dual saw(const Dual& u, float sharp) // -1 .. 1, sharp from 0 to below 1
  {
    const Dual s = sharp * sine(u), c = 1 - sharp * cosine(u);
    return arctan(s / c) * (1 / asinf(sharp));
  }
  inline Dual triangle(const Dual& u) { const Dual s = .97f * sine(u); return chain(s, asinf(s.v) * .7f, .7f / sqrtf(1 - s.v * s.v)); }
  inline Dual box(const Dual& u, float sharp) { return tanH(sharp * sine(u)); } // a square wave with soft edges

  // complex numbers
  struct Complex { Dual re, im; };
  inline Complex times(const Complex& a, const Complex& b) { return { a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re }; }
  inline Complex over(const Complex& a, const Complex& b, float e) // the pole is a smooth hill of radius e
  {
    const Dual d = square(b.re) + square(b.im) + e * e;
    return { (a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d };
  }
  // the direction of z turned into waves: cos(n angle), calm at the centre
  inline Complex spokes(const Dual& a, const Dual& b, int n)
  {
    const Dual r = length(a, b, .5f);
    const Complex unit = { a / r, b / r };
    Complex z = unit;
    for (int i = 1; i < n; ++i) z = times(z, unit);
    return z;
  }

  // a function of one to three values; k is a random constant from 0 to 1 that belongs to its place in a formula
  struct Function
  {
    const char* name;
    Dual (*eval)(const Dual* u, float k);
    float rate; // how much faster its waves run than what comes in; 0: it makes no waves, so it never fades
    float rest; // its average, to which it fades
  };

  const Function unaries[] =
  {
    { "sine", [](const Dual* u, float) { return 2 * sine(*u); }, 1, 0 },
    { "square wave", [](const Dual* u, float k) { return 1.7f * box(*u, 1.5f + 3 * k); }, 2, 0 },
    { "triangle", [](const Dual* u, float) { return 1.8f * triangle(*u); }, 1.5f, 0 },
    { "saw", [](const Dual* u, float k) { return 1.8f * saw(*u, .6f + .28f * k); }, 2.5f, 0 },
    { "pulses", [](const Dual* u, float k) { return 3.5f * exponential((2 + 6 * k) * (cosine(*u) - 1)) - 1; }, 2.5f, -.44f },
    { "threads", [](const Dual* u, float) { return 3.5f * root(square(sine(*u)) + .015f) - 2.2f; }, 3, .17f },
    { "two waves", [](const Dual* u, float k) { return 1.4f * sine(*u) + .9f * sine(2 * *u + 6.2832f * k); }, 2, 0 },
    { "beats", [](const Dual* u, float k) { return 1.3f * (sine(2 * *u) + sine((2.3f + .5f * k) * *u)); }, 2.6f, 0 },
    { "golden waves", [](const Dual* u, float) { return 1.2f * (sine(*u) + sine(1.618f * *u + 1) + .6f * sine(2.618f * *u + 2)); }, 2.6f, 0 },
    { "gliding wave", [](const Dual* u, float k) { return 2 * sine(*u + (1 + 1.5f * k) * sine(.5f * *u)); }, 2, 0 },
    { "echo wave", [](const Dual* u, float k) { return 2 * sine((2 + 2.5f * k) * sine(*u)); }, 3.5f, 0 },
    { "octaves", [](const Dual* u, float) { return 1.6f * sine(*u) + .8f * sine(2 * *u + 1) + .5f * sine(4 * *u + 2); }, 3.5f, 0 },
    { "cubed sine", [](const Dual* u, float) { const Dual s = sine(*u); return 2.2f * s * s * s; }, 2, 0 },
    { "half wave", [](const Dual* u, float) { return 2.6f * larger(sine(*u), 0) - .9f; }, 1.6f, 0 },
    { "double line", [](const Dual* u, float k) { return 1.7f * tanH(3 * (square(sine(*u)) - .2f - .5f * k)); }, 3, .2f },
    { "bar code", [](const Dual* u, float k) { return 1.7f * tanH(2 * (sine(1.3f * *u) + sine((2 + k) * *u + 6 * k))); }, 4, 0 },
    { "resonance", [](const Dual* u, float k) { return (1.6f + k) * sine(*u) / (1.35f + .4f * k + cosine(*u)); }, 2.5f, 0 },
    { "noise", [](const Dual* u, float k)
      {
        const float p = 20 * k;
        return 1.1f * (sine(.71f * *u + p) + sine(1.13f * *u + 2.3f * p + 1) + .8f * sine(1.87f * *u + 1.7f * p + 2) + .5f * sine(3.1f * *u + 3.1f * p + 4));
      }, 2.5f, 0 },
    { "sinc", [](const Dual* u, float k)
      {
        const Dual t = (1.5f + 1.5f * k) * *u;
        if (fabsf(t.v) < .05f) return chain(t, 4 * (1 - t.v * t.v / 6), -4 * t.v / 3);
        return 4 * sine(t) / t;
      }, 2.5f, 0 },
    { "ringing", [](const Dual* u, float k) { const Dual r = magnitude(*u, .4f); return 3 * cosine((1.5f + 2 * k) * r) / root(.6f + r); }, 2.8f, 0 },
    { "wave packet", [](const Dual* u, float k) { return 3 * sine((2.5f + 2 * k) * *u) * exponential(-.18f * square(*u)); }, 3.8f, 0 },
    { "quiet middle", [](const Dual* u, float) { const Dual q = square(*u); return 2.4f * sine(2 * *u) * q / (2.5f + q); }, 2, 0 },
    { "chirp", [](const Dual* u, float k) { return 2 * sine((.8f + k) * square(*u) / root(1 + .16f * square(*u))); }, 4, 0 },
    { "slowing wave", [](const Dual* u, float k) { return 2 * sine((3 + 3 * k) * arcsinh(1.5f * *u)); }, 4, 0 },
    { "speeding wave", [](const Dual* u, float k) { return 2 * sine(4 * exponential(soft((.3f + .2f * k) * *u, 1.5f))); }, 4, .7f },
    { "Chebyshev", [](const Dual* u, float k) // a polynomial that swings between -1 and 1
      {
        const Dual t = soft(.5f * *u, 1), t2 = 2 * square(t) - 1, t3 = t * (4 * square(t) - 3);
        return 2 * (k < .33f ? t3 : k < .67f ? 2 * t2 * t3 - t : 2 * square(t3) - 1);
      }, 2, 0 },
    { "bump", [](const Dual* u, float k) { return 4.5f * exponential(-(.25f + k) * square(*u)) - 1.2f; }, 0, 0 },
    { "bell", [](const Dual* u, float k) { return 4.5f / (1 + (.3f + 1.2f * k) * square(*u)) - 1.5f; }, 0, 0 },
    { "sombrero", [](const Dual* u, float k) { const Dual q = (.5f + k) * square(*u); return 3.5f * (1 - q) * exponential(-.5f * q); }, 0, 0 },
    { "crater", [](const Dual* u, float k) { return 4 * exponential(-1.5f * square(magnitude(*u, .3f) - 1 - 1.5f * k)) - 1; }, 0, 0 },
    { "wiggle", [](const Dual* u, float k) { return 4.5f * *u / (.6f + k + square(*u)); }, 0, 0 },
    { "step", [](const Dual* u, float k) { return 2.2f * tanH((.7f + 2 * k) * *u); }, 0, 0 },
    { "staircase", [](const Dual* u, float k) { const float s = .7f + .8f * k; return soft(stairs(*u * s) * (1 / s)); }, 0, 0 },
    { "ripple stairs", [](const Dual* u, float k) { return soft(*u + (.5f + .5f * k) * sine(3 * *u)); }, 0, 0 },
    { "abs", [](const Dual* u, float) { return soft(1.3f * magnitude(*u) - 1.5f); }, 0, 0 },
    { "opposite", [](const Dual* u, float) { return soft(-*u); }, 0, 0 },
    { "parabola", [](const Dual* u, float k) { return soft((.4f + .4f * k) * square(*u) - 1.5f); }, 0, 0 },
    { "cube", [](const Dual* u, float k) { return soft((.15f + .2f * k) * *u * square(*u) - k * *u); }, 0, 0 },
    { "root", [](const Dual* u, float) { return soft(1.5f * *u / root(magnitude(*u, .3f))); }, 0, 0 },
    { "log", [](const Dual* u, float) { return soft(1.2f * logarithm(square(*u) + .06f)); }, 0, 0 },
    { "asinh", [](const Dual* u, float k) { return soft(1.2f * arcsinh((1 + 3 * k) * *u)); }, 0, 0 },
    { "ramp", [](const Dual* u, float) { return soft(1.4f * larger(*u, 0) - .8f); }, 0, 0 },
    { "hollow", [](const Dual* u, float k) { const Dual m = magnitude(*u, .3f); return soft(magnitude(m - 1.2f - k) * 1.8f - 1.4f); }, 0, 0 },
  };

  const Function binaries[] =
  {
    { "sum", [](const Dual* u, float) { return soft(u[0] + u[1]); }, 0, 0 },
    { "difference", [](const Dual* u, float) { return soft(u[0] - u[1]); }, 0, 0 },
    { "product", [](const Dual* u, float) { return soft(.8f * u[0] * u[1]); }, 0, 0 },
    { "larger", [](const Dual* u, float) { return soft(larger(u[0], u[1])); }, 0, 0 },
    { "smaller", [](const Dual* u, float) { return soft(smaller(u[0], u[1])); }, 0, 0 },
    { "distance", [](const Dual* u, float) { return soft(1.3f * length(u[0], u[1]) - 1.8f); }, 0, 0 },
    { "diamond", [](const Dual* u, float) { return soft(magnitude(u[0]) + magnitude(u[1]) - 2); }, 0, 0 },
    { "rounded box", [](const Dual* u, float) { return soft(1.4f * root(root(square(square(u[0])) + square(square(u[1])) + .02f)) - 1.8f); }, 0, 0 },
    { "gap", [](const Dual* u, float) { return soft(1.2f * magnitude(u[0] - u[1]) - 1.5f); }, 0, 0 },
    { "damped", [](const Dual* u, float) { return soft(2 * u[0] / (1 + magnitude(u[1]))); }, 0, 0 },
    { "masked", [](const Dual* u, float k) { return soft(1.6f * u[0] * between((1 + 2 * k) * u[1])); }, 0, 0 },
    { "terraces", [](const Dual* u, float) { return soft(stairs(.8f * u[0]) * 1.25f + .8f * u[1]); }, 0, 0 },
    { "saddle", [](const Dual* u, float) { return soft(.5f * (square(u[0]) - square(u[1]))); }, 0, 0 },
    { "monkey saddle", [](const Dual* u, float) { const Dual a = soft(u[0], 4), b = soft(u[1], 4); return soft(.2f * a * (square(a) - 3 * square(b))); }, 0, 0 },
    { "inverse", [](const Dual* u, float k) { return soft(4 * over({ 1, 0 }, { u[0] + k - .5f, u[1] }, .5f).re); }, 0, 0 },
    { "two poles", [](const Dual* u, float k) // rings around two points, squeezed between them
      {
        const float d = 1 + k;
        return 2 * sine((1.2f + k) * logarithm((square(u[0] - d) + square(u[1]) + .15f) / (square(u[0] + d) + square(u[1]) + .15f)));
      }, 2.5f, 0 },
    { "airfoil", [](const Dual* u, float k) { const Complex z = { u[0], u[1] }; return soft(1.2f * u[1] - (1 + 2 * k) * -over({ 1, 0 }, z, .5f).im); }, 0, 0 },
    { "dipole", [](const Dual* u, float k)
      {
        const float d = .7f + k;
        return soft(1.5f * logarithm((square(u[0] - d) + square(u[1]) + .1f) / (square(u[0] + d) + square(u[1]) + .1f)));
      }, 0, 0 },
    { "directions", [](const Dual* u, float k) { return 2.2f * spokes(u[0], u[1], 2 + (int)(4.99f * k)).re; }, 0, 0 },
    { "sine of sum", [](const Dual* u, float) { return 2 * sine(u[0] + u[1]); }, 1.5f, 0 },
    { "sine of product", [](const Dual* u, float k) { return 2 * sine(soft((.8f + k) * u[0] * u[1], 9)); }, 3, 0 },
    { "egg box", [](const Dual* u, float) { return 2.5f * sine(1.3f * u[0]) * cosine(1.3f * u[1]); }, 1.5f, 0 },
    { "ringed cells", [](const Dual* u, float k) { return 2 * sine((3 + 3 * k) * sine(u[0]) * sine(u[1])); }, 4, 0 },
    { "checkers", [](const Dual* u, float k) { return 1.7f * tanH((2 + 4 * k) * sine(1.3f * u[0]) * sine(1.3f * u[1])); }, 3, 0 },
    { "plaid", [](const Dual* u, float k) { return box(1.4f * u[0], 3) + (.6f + .6f * k) * box(1.4f * u[1], 3); }, 3, 0 },
    { "bits", [](const Dual* u, float) // like the bits of two numbers, compared octave by octave
      {
        Dual sum = 0, a = u[0], b = u[1];
        for (float share = 1.2f; share > .2f; share *= .55f, a = 2 * a, b = 2 * b) sum = sum + share * box(a, 2.5f) * box(b, 2.5f);
        return sum;
      }, 4, 0 },
    { "rings", [](const Dual* u, float k) { return 2 * sine((1.5f + 1.5f * k) * length(u[0], u[1], .4f)); }, 2.5f, 0 },
    { "two ring systems", [](const Dual* u, float k)
      {
        const float d = 1 + k;
        return 1.3f * (sine(2 * length(u[0] - d, u[1], .4f)) + sine(2 * length(u[0] + d, u[1], .4f)));
      }, 2, 0 },
    { "spiral", [](const Dual* u, float k)
      {
        const Dual r = (1.2f + k) * length(u[0], u[1], .4f);
        const Complex z = spokes(u[0], u[1], 1 + (int)(3.99f * k));
        return 2 * (z.re * cosine(r) - z.im * sine(r));
      }, 2.2f, 0 },
    { "bent wave", [](const Dual* u, float k) { return 2 * sine(1.3f * u[0] + (1 + 1.5f * k) * sine(u[1])); }, 2, 0 },
    { "swelling wave", [](const Dual* u, float) { return 2.2f * sine(2 * u[0]) * (.55f + .45f * sine(u[1])); }, 2, 0 },
    { "Lissajous", [](const Dual* u, float k) { return 1.3f * (sine((2 + (int)(1.99f * k)) * u[0]) - sine(3 * u[1] + 3 * k)); }, 3, 0 },
    { "honeycomb", [](const Dual* u, float) { return 1.1f * (cosine(1.5f * u[0]) + cosine(.75f * u[0] + 1.3f * u[1]) + cosine(.75f * u[0] - 1.3f * u[1])); }, 1.6f, 0 },
    { "quasicrystal", [](const Dual* u, float)
      {
        Dual sum = 0;
        for (int i = 0; i < 5; ++i) sum = sum + cosine(2 * cosf(.62832f * i) * u[0] + 2 * sinf(.62832f * i) * u[1]);
        return sum;
      }, 2, 0 },
    { "clouds", [](const Dual* u, float k)
      {
        Dual sum = 0;
        for (int i = 0; i < 5; ++i)
        {
          const float angle = 2.4f * i + 6 * k, pace = .8f + .3f * i;
          sum = sum + sine(pace * cosf(angle) * u[0] + pace * sinf(angle) * u[1] + 1.7f * i * i + 9 * k);
        }
        return 1.1f * sum;
      }, 1.8f, 0 },
    { "magnets", [](const Dual* u, float k) { return 1.8f * sine(1.2f * u[0]) / (1.4f + .5f * k + cosine(1.2f * u[1])); }, 2, 0 },
    { "leaning saw", [](const Dual* u, float k) { return 1.8f * saw(1.5f * u[0] + (1 + k) * tanH(u[1]), .8f); }, 3, 0 },
    { "exponential map", [](const Dual* u, float) { return soft(1.3f * exponential(soft(.5f * u[0], 1.2f)) * cosine(1.5f * u[1])); }, 2.5f, 0 },
    { "marble", [](const Dual* u, float k) { return 2 * sine(u[0] + (.8f + k) * sine(1.4f * u[1] + (.8f + k) * sine(1.7f * u[0]))); }, 3, 0 },
    { "triangles", [](const Dual* u, float k)
      {
        const Dual a = .7f * u[0], b = 1.2124f * u[1];
        return 1.7f * tanH((4 + 5 * k) * sine(2 * a) * sine(a + b) * sine(a - b));
      }, 3, 0 },
  };

  const Function ternaries[] =
  {
    { "blend", [](const Dual* u, float k) { return soft(mix(u[0], u[1], between((1 + 3 * k) * u[2]))); }, 0, 0 },
    { "stripes of both", [](const Dual* u, float k) { return soft(mix(u[0], u[1], .5f + .5f * box(1.5f * u[2], 1.5f + 3 * k))); }, 0, 0 },
    { "middle one", [](const Dual* u, float) { return soft(1.3f * larger(smaller(u[0], u[1]), smaller(larger(u[0], u[1]), u[2]))); }, 0, 0 },
    { "rotation", [](const Dual* u, float) { return soft(u[0] * cosine(.8f * u[2]) + u[1] * sine(.8f * u[2])); }, 0, 0 },
    { "gyroid", [](const Dual* u, float) { return 1.8f * (sine(u[0]) * cosine(u[1]) + sine(u[1]) * cosine(u[2]) + sine(u[2]) * cosine(u[0])); }, 1.5f, 0 },
    { "three waves", [](const Dual* u, float) { return 3.5f * sine(u[0]) * sine(u[1]) * sine(u[2]); }, 1.6f, 0 },
    { "distance in space", [](const Dual* u, float) { return soft(1.2f * root(square(u[0]) + square(u[1]) + square(u[2]) + .05f) - 2.2f); }, 0, 0 },
    { "bent product", [](const Dual* u, float k) { return 2 * sine(soft(.5f * u[0] * u[1], 6) + (1 + k) * u[2]); }, 2.5f, 0 },
  };

  template <int n> constexpr int countOf(const Function (&)[n]) { return n; }

  // How many functions of each list a generation chooses from. Never change a line that is in use.
  struct PoolSize { int count[3]; };
  inline PoolSize poolOf(int /*generation*/) { return {{ 43, 40, 8 }}; } // 3
  const Function* const pools[3] = { unaries, binaries, ternaries };

  // A value of the function at a place in a formula. Where what comes in changes faster than the limit,
  // its waves would be too fine to see, so they fade to their average, as they do for the eye.
  inline Dual apply(const Function& f, const Dual* u, int arity, float k, float limit)
  {
    Dual in[3];
    float slope = 0;
    for (int i = 0; i < arity; ++i)
    {
      in[i] = tame(u[i]);
      slope = std::max(slope, in[i].Slope2());
    }
    const Dual value = f.eval(in, k);
    slope = f.rate * sqrtf(slope);
    if (slope <= limit) return value;
    const float t = std::min(1.f, slope / limit - 1), stays = 1 - t*t*(3 - 2*t);
    return { f.rest + (value.v - f.rest) * stays, value.x * stays, value.y * stays };
  }
}
