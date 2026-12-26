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
