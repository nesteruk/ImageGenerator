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

class PaletteColoring : public ColoringAlgorithm
{
  typedef array<float, 3> color;
  array<color, paletteStops> stops; // OKLab: equal steps look equally large
  float hueSwing;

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

public:
  PaletteColoring()
  {
    const auto& palette = palettes[randint(sizeof(palettes) / sizeof(palettes[0]))];
    bool reversed = randint(2) == 1;
    for (int i = 0; i < paletteStops; ++i)
      stops[i] = toLab(palette[reversed ? paletteStops - 1 - i : i]);
    hueSwing = randrange(.15f, .5f); // radians
  }

  virtual void Value(float level, float accent, float &r, float &g, float &b) const override
  {
    // each colour is a band with a soft edge, which keeps the shapes readable
    float position = level * paletteStops - .5f;
    int band = std::max(0, std::min(paletteStops - 2, (int)floorf(position)));
    float t = std::max(0.f, std::min(1.f, (position - band - .5f) * 4 + .5f));
    t = t*t*(3 - 2 * t);

    color c;
    for (int i = 0; i < 3; ++i)
      c[i] = stops[band][i] + (stops[band + 1][i] - stops[band][i]) * t;

    // gentle shading inside a band, and a slow drift of hue across the image
    float inBand = level * paletteStops - floorf(level * paletteStops);
    c[0] += .05f * (inBand - .5f) + .05f * (accent - .5f);
    float angle = hueSwing * (2 * accent - 1);
    float ca = c[1] * cosf(angle) - c[2] * sinf(angle);
    float cb = c[1] * sinf(angle) + c[2] * cosf(angle);

    float l = c[0] + .3963377774f*ca + .2158037573f*cb;
    float m = c[0] - .1055613458f*ca - .0638541728f*cb;
    float s = c[0] - .0894841775f*ca - 1.2914855480f*cb;
    l = l*l*l; m = m*m*m; s = s*s*s;
    r = std::max(0.f, std::min(1.f, 4.0767416621f*l - 3.3077115913f*m + .2309699292f*s));
    g = std::max(0.f, std::min(1.f, -1.2684380046f*l + 2.6097574011f*m - .3413193965f*s));
    b = std::max(0.f, std::min(1.f, -.0041960863f*l - .7034186147f*m + 1.7076147010f*s));
  }
};
