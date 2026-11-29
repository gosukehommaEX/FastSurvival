// Runs cond_power() of src/condpower_algo.h on the cases of make_cases.py and
// prints one value per case (17 significant digits).
// Build: g++ -O2 -std=c++11 -I ../../src -o harness harness.cpp
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "condpower_algo.h"

static double parse(const std::string& s) {
  if (s == "inf") return std::numeric_limits<double>::infinity();
  if (s == "-inf") return -std::numeric_limits<double>::infinity();
  return std::strtod(s.c_str(), nullptr);
}

int main(int argc, char** argv) {
  std::ifstream in(argc > 1 ? argv[1] : "cases.txt");
  std::string line;
  while (std::getline(in, line)) {
    std::istringstream ss(line);
    std::string t;
    std::vector<std::string> tok;
    while (ss >> t) tok.push_back(t);
    const int r = std::atoi(tok[0].c_str());
    const int nk = std::atoi(tok[1].c_str());
    const double z = parse(tok[2]), info_j = parse(tok[3]), theta = parse(tok[4]);
    std::vector<double> info(nk), lower(nk), upper(nk);
    for (int k = 0; k < nk; ++k) {
      info[k] = parse(tok[5 + k]);
      lower[k] = parse(tok[5 + nk + k]);
      upper[k] = parse(tok[5 + 2 * nk + k]);
    }
    std::printf("%.17g\n", condpower::cond_power(z, info_j, info, theta, lower, upper, r));
  }
  return 0;
}
