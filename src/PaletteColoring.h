#pragma once

#include "Random.h"
#include "ColoringAlgorithm.h"

// Five colours each; none is close to black or white.
// Neighbours in a palette end up next to each other in the image.
const int paletteStops = 5;
const uint32_t palettes[][paletteStops] =
{
  { 0x264653, 0x2A9D8F, 0xE9C46A, 0xF4A261, 0xE76F51 },
  { 0x355070, 0x6D597A, 0xB56576, 0xE56B6F, 0xEAAC8B },
  { 0x1D5C73, 0x4FA3B5, 0xF0DFB8, 0xEE9B4A, 0xB5452F },
  { 0x5B3A8C, 0xA45CB8, 0xF08FA0, 0xF9CF9B, 0x5FA8A0 },
  { 0x3B5B45, 0x86A369, 0xEBDDA6, 0xD9893F, 0x8E3B34 },
  { 0x2F4B8F, 0x5C93D6, 0xE6E2D3, 0xF2B53C, 0xD8573C },
  { 0x7A2E4D, 0xD1495B, 0xEDAE49, 0x66A182, 0x2E5E7E },
  { 0x3D405B, 0x81B29A, 0xF1E3C6, 0xF2CC8F, 0xE07A5F },
  { 0x2B6777, 0xC8D8C5, 0x52AB98, 0xF2A488, 0xB24C63 },
  { 0x54426B, 0xE3A6A1, 0x8E6C9E, 0xF0D9B5, 0x4C8C9B },
  { 0x8C4A2F, 0xE8C69A, 0x4E7F86, 0xD98452, 0x35506B },
  { 0x44633F, 0xE4C95B, 0x4B8E8D, 0xEDE0BE, 0xC4553B },
};

// How to colour a picture. None of the settings changes its shapes.
struct Look
{
  bool smooth;     // continuous fades, or flat bands with soft edges
  float vividness; // 0 (muted) .. 1; negative lets the seed decide
  int colors;      // 1 to 3 hues, or 0 for the five-colour palettes; negative lets the seed decide
};

class PaletteColoring : public ColoringAlgorithm
{
  typedef array<float, 3> color;
  array<color, paletteStops> stops; // OKLab, by Björn Ottosson: equal steps look equally large
  float hueSwing;
  bool smooth;
  float vividness;
  const Look look;  // what was asked for
  const bool ramps; // see Ramp

  static float toLinear(float c) { return c <= .04045f ? c / 12.92f : powf((c + .055f) / 1.055f, 2.4f); }

  static color toLab(uint32_t hex)
  {
    float r = toLinear((hex >> 16 & 255) / 255.f);
    float g = toLinear((hex >> 8 & 255) / 255.f);
    float b = toLinear((hex & 255) / 255.f);
    float l = cbrtf(.4122214708f*r + .5363325363f*g + .0514459929f*b);
    float m = cbrtf(.2119034982f*r + .6806995451f*g + .1073969566f*b);
    float s = cbrtf(.0883024619f*r + .2817188376f*g + .6299787005f*b);
    return {{ .2104542553f*l + .7936177850f*m - .0040720468f*s,
              1.9779984951f*l - 2.4285922050f*m + .4505937099f*s,
              .0259040371f*l + .7827717662f*m - .8086757660f*s }};
  }

  static void toRgb(const color& c, float chroma, float* rgb)
  {
    float ca = c[1] * chroma, cb = c[2] * chroma;
    float l = c[0] + .3963377774f*ca + .2158037573f*cb;
    float m = c[0] - .1055613458f*ca - .0638541728f*cb;
    float s = c[0] - .0894841775f*ca - 1.2914855480f*cb;
    l = l*l*l; m = m*m*m; s = s*s*s;
    rgb[0] = 4.0767416621f*l - 3.3077115913f*m + .2309699292f*s;
    rgb[1] = -1.2684380046f*l + 2.6097574011f*m - .3413193965f*s;
    rgb[2] = -.0041960863f*l - .7034186147f*m + 1.7076147010f*s;
  }

  static bool inGamut(const float* rgb)
  {
    return std::min({ rgb[0], rgb[1], rgb[2] }) >= 0 && std::max({ rgb[0], rgb[1], rgb[2] }) <= 1;
  }

  // flat bands with a soft edge and a gentle shading inside each band
  color Band(float level, float light) const
  {
    float position = level * paletteStops - .5f;
    int band = std::max(0, std::min(paletteStops - 2, (int)floorf(position)));
    float t = std::max(0.f, std::min(1.f, (position - band - .5f) * 4 + .5f));
    t = t*t*(3 - 2 * t);

    color c;
    for (int i = 0; i < 3; ++i)
      c[i] = stops[band][i] + (stops[band + 1][i] - stops[band][i]) * t;
    float inBand = level * paletteStops - floorf(level * paletteStops);
    c[0] += .05f * (inBand - .5f) + light;
    return c;
  }

  // a smooth curve (Catmull-Rom) through the colours, which never stands still
  color Fade(float level, float light) const
  {
    float position = level * (paletteStops - 1);
    int i1 = std::max(0, std::min(paletteStops - 2, (int)position));
    int i0 = std::max(0, i1 - 1), i2 = i1 + 1, i3 = std::min(paletteStops - 1, i1 + 2);
    float t = position - i1;
    float wave = 6.2832f * t;
    t -= .6f * sinf(wave) / 6.2832f; // lingers at each colour, so that the shapes stay readable

    color c;
    for (int i = 0; i < 3; ++i)
    {
      float a = stops[i0][i], b = stops[i1][i], d = stops[i2][i], e = stops[i3][i];
      c[i] = b + .5f * t * (d - a + t * (2*a - 5*b + 4*d - e + t * (3 * (b - d) + e - a)));
    }
    c[0] += light - .035f * cosf(wave); // each colour deepens towards its middle and glows at its edges
    return c;
  }

  // one shade: lightness 0 (near-black) .. 1 (near-white), strongest in between
  static color shade(float hue, float chroma, float lightness)
  {
    float yellow = std::max(0.f, cosf(hue - 1.8f));
    float middle = 4 * lightness * (1 - lightness);
    hue -= .5f * yellow * (1 - lightness);                       // dark yellow turns to brown, not to mud
    float l = .2f + .76f * lightness + .13f * yellow * middle;  // and yellow needs light to look clean
    float c = chroma * (.12f + .88f * middle);
    return {{ l, c * cosf(hue), c * sinf(hue) }};
  }

  // Shades of one, two or three hues; the near-black and near-white between them are neutral.
  void Generate(int hues)
  {
    float hue[3], chroma[3];
    hue[0] = randrange(0, 6.2832f);
    hue[1] = hue[0] + (randint(2) ? 1 : -1) * randrange(1.2f, 3.1f);
    hue[2] = hue[0] + (hue[1] > hue[0] ? -1 : 1) * randrange(1.2f, 2.1f);
    for (float& c : chroma) c = randrange(.07f, .13f);

    if (hues == 1)
    {
      float middle = randrange(.42f, .58f); // darker or lighter as a whole
      const float light[paletteStops] = { 0, middle - .26f, middle, middle + .26f, 1 };
      for (int i = 0; i < paletteStops; ++i) stops[i] = shade(hue[0], chroma[0], light[i]);
    }
    else if (hues == 2)
      stops = {{ shade(hue[0], chroma[0], .05f), shade(hue[0], chroma[0], .5f), shade(hue[0], chroma[0], .97f),
                 shade(hue[1], chroma[1], .55f), shade(hue[1], chroma[1], .1f) }};
    else
      stops = {{ shade(hue[0], chroma[0], .4f), shade(hue[0], chroma[0], .95f), shade(hue[1], chroma[1], .5f),
                 shade(hue[1], chroma[1], .05f), shade(hue[2], chroma[2], .65f) }};
  }

  // Often two or three hues run from dark to light only once, which looks calmer, and the ends
  // are not always near-black and near-white: ink on tinted paper, or light on a deep colour.
  void Ramp(int hues)
  {
    const bool once = randint(5) < 3, deep = randint(3) == 0, tinted = randint(3) == 0, falling = randint(2) == 0;
    const float low = deep ? randrange(.12f, .28f) : .03f, high = tinted ? randrange(.72f, .88f) : .98f;
    const float hue = randrange(0, 6.2832f), away = (randint(2) ? 1 : -1) * randrange(.9f, 3.1f), chroma = randrange(.07f, .13f);
    if (!once) return;
    for (int i = 0; i < paletteStops; ++i)
    {
      const float t = i / (paletteStops - 1.f);
      const float turned = hues == 1 ? 0 : hues == 2 ? (i < 2 ? 0 : i == 2 ? .5f : 1) * away : (i < 2 ? 0 : i == 2 ? 1 : .5f) * away;
      stops[i] = shade(hue + turned, chroma, low + (high - low) * t);
      if (hues == 2 && i == 2) { stops[i][1] *= .6f; stops[i][2] *= .6f; } // no third hue on the way
    }
    if (falling) reverse(stops.begin(), stops.end());
  }

  // all hues, and the shades between near-black and near-white lighter or darker
  void Turn(float turn, float light)
  {
    for (color& c : stops)
    {
      const float middle = std::max(0.f, 4 * c[0] * (1 - c[0])); // near-black and near-white stay
      c = {{ c[0] + light * middle, c[1] * cosf(turn) - c[2] * sinf(turn), c[1] * sinf(turn) + c[2] * cosf(turn) }};
    }
  }

  // one of the five-colour palettes; returns whether it is reversed
  bool PickPalette()
  {
    const auto& palette = palettes[randint(sizeof(palettes) / sizeof(palettes[0]))];
    const bool reversed = randint(2) == 1;
    for (int i = 0; i < paletteStops; ++i)
      stops[i] = toLab(palette[reversed ? paletteStops - 1 - i : i]);
    return reversed;
  }

  // shades of one to three hues, mostly one; false if the look asks for the palettes
  bool PickHues(bool reversed)
  {
    const int roll = randint(10), hues = look.colors < 0 ? (roll < 6 ? 1 : roll < 9 ? 2 : 3) : look.colors;
    if (hues == 0) return false;
    Generate(hues);
    if (reversed) reverse(stops.begin(), stops.end());
    if (ramps) Ramp(hues);
    return true;
  }

public:
  PaletteColoring(const Look& look, bool ramps = false) : smooth(look.smooth), look(look), ramps(ramps)
  {
    const bool reversed = PickPalette();
    hueSwing = randrange(.15f, .5f); // radians
    vividness = sqrtf(randfloat());  // more often vivid than muted
    if (look.vividness >= 0) vividness = look.vividness;

    if (!PickHues(reversed)) return; // the palette above
    hueSwing *= .25f; // one tone has to stay one tone
  }

  virtual void Vary(float amount) override
  {
    // all hues together, so that they still go with each other
    const float turn = drift(1.2f * amount), light = drift(.12f * amount);
    Turn(turn, light);
    vividness = std::max(0.f, std::min(1.f, vividness + drift(amount)));
  }

  virtual void Explore(float amount) override
  {
    if (amount < .15f)
    {
      const float turn = (randint(2) ? 1 : -1) * randrange(.35f, 1.4f), light = .04f * randfloat2();
      Turn(turn, light);
      if (look.vividness < 0) vividness = std::max(0.f, std::min(1.f, vividness + .3f * randfloat2()));
      return;
    }
    // Another scheme. Mostly what was dark stays dark, so that the picture can be recognised.
    const float rise = stops[paletteStops - 1][0] - stops[0][0];
    const bool reversed = PickPalette();
    PickHues(reversed);
    const float now = stops[paletteStops - 1][0] - stops[0][0];
    if (rise * now < 0 && !chance(amount)) reverse(stops.begin(), stops.end());
    const float strength = sqrtf(randfloat());
    if (look.vividness < 0) vividness = strength;
  }

  virtual void Value(float level, float accent, float &r, float &g, float &b) const override
  {
    // a slow drift of light and hue across the image
    float light = .05f * (accent - .5f);
    color c = smooth ? Fade(level, light) : Band(level, light);
    float angle = hueSwing * (2 * accent - 1);
    float ca = c[1] * cosf(angle) - c[2] * sinf(angle);
    float cb = c[1] * sinf(angle) + c[2] * cosf(angle);

    float chroma = 1 + .8f * vividness;
    c = {{ c[0] + .15f * vividness * (c[0] - .68f), ca * chroma, cb * chroma }};
    c[0] = std::max(0.f, c[0]);

    const bool adjust = smooth || vividness > 0; // flat and muted is the original look, left as it was
    float glare = std::max(0.f, c[0] - .84f);
    if (adjust) c[0] -= 2.5f * glare * glare; // keeps the lightest parts off pure white

    float rgb[3];
    toRgb(c, 1, rgb);
    if (adjust && !inGamut(rgb))
    {
      // too strong for the screen: find the strongest colour of this hue that fits
      float low = 0, high = 1;
      for (int i = 0; i < 10; ++i)
      {
        float middle = (low + high) / 2;
        toRgb(c, middle, rgb);
        (inGamut(rgb) ? low : high) = middle;
      }
      toRgb(c, low, rgb);
    }
    r = std::max(0.f, std::min(1.f, rgb[0]));
    g = std::max(0.f, std::min(1.f, rgb[1]));
    b = std::max(0.f, std::min(1.f, rgb[2]));
  }
};
