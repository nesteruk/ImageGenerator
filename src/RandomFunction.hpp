#pragma once

#include "Random.h"
#include "functions.h"

#define UNARY 0
#define BINARY 1
#define TERMINALINDEX 2
#define TERMINALVALUE 3

class RandomFunction
{
  int type;
  int index;
  float value;
  RandomFunction *lhs;
  RandomFunction *rhs;
  size_t unaryFunctionCount;
  size_t binaryFunctionCount;
  bool vectorize;
public:
  RandomFunction(int count, int depth)
  {
    unaryFunctionCount = unaryFunctions.size();
    binaryFunctionCount = binaryFunctions.size();

    lhs = nullptr;
    rhs = nullptr;
    int r = randint(100);
    if (depth < 2)
    {
      if (r < 10)
      {
        value = randfloat2();
        type = TERMINALVALUE;
      }
      else 
      {
        index = randint(count);
        type = TERMINALINDEX;
      }
    } 
    else 
    {
      if (r < 2)
      {
        index = randint(count);
        type = TERMINALINDEX;
      }
      else if(r > 50 && depth < 4 )
      {
        do {
          delete lhs;
          lhs = new RandomFunction(count, depth - 1);
          type = UNARY;
          index = randint(unaryFunctionCount);
        } while (lhs->type == TERMINALVALUE);
      }
      else
      {
        do {
          delete lhs;
          delete rhs;
          lhs = new RandomFunction(count, depth - 1);
          rhs = new RandomFunction(count, depth - 1);
        } while ((*lhs == *rhs) || 
          (lhs->type == TERMINALVALUE && rhs->type == TERMINALVALUE));
        type = BINARY;
        index = randint(binaryFunctionCount);
      }
    }
  }

  ~RandomFunction()
  {
    delete lhs;
    delete rhs;
  }

  bool operator==(const RandomFunction& other)
  {
    if (type != other.type) return false;

    switch (type)
    {
    case UNARY:
      return index == other.index && *lhs == *other.lhs;
    case BINARY:
      return index == other.index && *lhs == *other.lhs && *rhs == *other.rhs;
    case TERMINALVALUE:
      return value == other.value;
    case TERMINALINDEX:
      return index == other.index;
    }
    return false;
  }

  friend ostream& operator<<(ostream& os, const RandomFunction& f)
  {
    switch (f.type)
    {
    case UNARY:
      os << "U" << f.index << "(" << *f.lhs << ")";
      break;
    case BINARY:
      os << "B" << f.index << "(" << *f.lhs << "," << *f.rhs << ")";
      break;
    case TERMINALVALUE:
      os << f.value;
      break;
    case TERMINALINDEX:
      switch (f.index)
      {
      case 0: os << "x"; break;
      case 1: os << "y"; break;
      case 2: os << "r"; break; // distance from a random centre
      case 3: os << "d"; break; // diagonal
      }
    }
    return os;
  }

  // params holds one value for each of the count inputs given to the constructor
  float Eval(const float* params) const
  {
    float result = 0;
    switch (type)
    {
    case UNARY:
      result = unaryFunctions[index](lhs->Eval(params));
      break;
    case BINARY:
      result = binaryFunctions[index](lhs->Eval(params), rhs->Eval(params));
      break;
    case TERMINALVALUE:
      result = value;
      break;
    case TERMINALINDEX:
      result = params[index];
      break;
    }
    return result;
  }
};
