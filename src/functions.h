#pragma once

typedef function<float(float)> unaryFunction;
typedef function<float(float,float)> binaryFunction;

inline vector<unaryFunction> initUnaryFunctions()
{
  vector<unaryFunction> result { sinf, cosf /*, expf, sinhf, coshf, */ , tanhf };
  result.push_back([](float x) { return -x; });
  result.push_back([](float x) { return x*x; });
  result.push_back([](float x) { return x*x*x; });
  result.push_back([](float x) { return fabsf(x); });
  result.push_back([](float x) { return sqrtf(fabsf(x)); });
  result.push_back([](float x) { return 3 * sinf(x / 2); });
  result.push_back([](float x) { return 4 * fabsf(x / 4 - floorf(x / 4 + .5f)) - 1; }); // triangle wave
  return result;
}

inline vector<function<float(float,float)>> initBinaryFunctions()
{
  vector<binaryFunction> result;
  result.push_back([](float a, float b) { return a + b; });
  result.push_back([](float a, float b) { return a - b; });
  result.push_back([](float a, float b) { return a * b; });
    
  //result.push_back([](float a, float b) { return a / b; });
  result.push_back([](float a, float b) { return sin(a*b); });
  //result.push_back([](float a, float b) { return cos(a*b); });
  //result.push_back([](float a, float b) { return powf(a,b); });
  result.push_back([](float a, float b) { return std::max(a,b); });
  result.push_back([](float a, float b) { return std::min(a,b); });
  result.push_back([](float a, float b) { return 2 * sinf(a + b); });
  result.push_back([](float a, float b) { return 2 * sinf(a) * cosf(b); });
  result.push_back([](float a, float b) { return hypotf(a, b); });
  return result;
}

const vector<unaryFunction> unaryFunctions = initUnaryFunctions();
const vector<binaryFunction> binaryFunctions = initBinaryFunctions();