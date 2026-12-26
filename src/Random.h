#pragma once

// All randomness comes from here. mt19937 gives the same numbers on every
// platform (rand() does not), so a seed means the same picture everywhere.
inline mt19937& rng()
{
  thread_local mt19937 engine; // candidates are built in parallel
  return engine;
}

inline int randint(int count) { return rng()() % count; }           // 0 .. count-1
inline float randfloat() { return rng()() / 4294967296.f; }         // 0 .. 1
inline float randfloat2() { return 2 * randfloat() - 1.f; }         // -1 .. 1
inline float randrange(float a, float b) { return a + (b - a) * randfloat(); }

// Small changes for variations of a picture. About half of them do nothing, so that variations
// differ from each other in what they change, not only in how much.
inline bool chance(float p) { return randfloat() < p; }
inline float drift(float most) { return chance(.5f) ? most * randfloat2() : 0; } // to add
inline float stretch(float most) { return expf(drift(most)); }                    // to multiply by
