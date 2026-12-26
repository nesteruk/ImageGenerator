#pragma once

// A formula is made of two kinds of values:
// - a phase grows steadily across the image, like a coordinate, and never faster than its pace allows
// - a wave stays between about -1 and 1
// Keep it so. Plain products and powers of coordinates get steeper with distance from the
// origin, which leaves the middle of the image empty and fills its edges with fine lines.
typedef float (*unaryFunction)(float);
typedef float (*binaryFunction)(float, float);

// phase -> wave; all repeat every 2 pi, so that the angle around a centre has no seam
const unaryFunction waveFunctions[] =
{
  [](float p) { return sinf(p); },
  [](float p) { return sinf(p); },
  [](float p) { return tanhf(2.5f * sinf(p)) / .987f; },                  // stripes with soft edges
  [](float p) { return .6366f * asinf(.995f * sinf(p)); },                // triangle wave
  [](float p) { return 2 * sqrtf(fabsf(sinf(p / 2)) + .01f) - 1; },       // thin dark lines
  [](float p) { return .7f * sinf(p) + .42f * sinf(2 * p + 1); },         // a wide and a narrow stripe
};

// two waves -> wave
const binaryFunction waveCombinations[] =
{
  [](float a, float b) { return .7071f * (a + b); },                      // interference
  [](float a, float b) { return .7071f * (a + b); },
  [](float a, float b) { return a * b; },                                 // cells
  [](float a, float b) { return a * b; },
  [](float a, float b) { return std::max(a, b); },                        // one in front of the other
  [](float a, float b) { return a * (.55f + .45f * b); },                 // one fades the other in and out
  [](float a, float b) { return fabsf(a - b) - .7f; },                    // creases where they meet
};

// two phases -> phase
const binaryFunction phaseCombinations[] =
{
  [](float a, float b) { return a + b; },                                 // spirals, forks, arcs
  [](float a, float b) { return a + b; },
  [](float a, float b) { return hypotf(a, b); },                          // rings and ovals
  [](float a, float b) { return std::max(fabsf(a), fabsf(b)); },          // nested boxes
  [](float a, float b) { return fabsf(a) + b; },                          // zigzags
};
