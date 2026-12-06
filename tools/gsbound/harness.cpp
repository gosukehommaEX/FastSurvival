// Runs bounds_observed() of src/gsbound_algo.h on the cases of make_cases.py
// and prints the bounds of each case on one line (17 significant digits,
// "inf" and "nan" for the bounds without a value).
// Build: g++ -O2 -std=c++11 -I ../../src -o harness harness.cpp
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>
#include "gsbound_algo.h"

static double parse(const std::string& s) {
  if (s == "inf") return std::numeric_limits<double>::infinity();
  if (s == "-inf") return -std::numeric_limits<double>::infinity();
  if (s == "nan") return std::numeric_limits<double>::quiet_NaN();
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
    const int k_all = std::atoi(tok[1].c_str());
    std::vector<double> info(k_all), acum(k_all);
    for (int k = 0; k < k_all; ++k) {
      info[k] = parse(tok[2 + k]);
      acum[k] = parse(tok[2 + k_all + k]);
    }
    const std::vector<double> b = gsbound::bounds_observed(info, acum, r);
    for (int k = 0; k < k_all; ++k) {
      if (k > 0) std::printf(" ");
      if (std::isnan(b[k])) {
        std::printf("nan");
      } else if (std::isinf(b[k])) {
        std::printf(b[k] > 0 ? "inf" : "-inf");
      } else {
        std::printf("%.17g", b[k]);
      }
    }
    std::printf("\n");
  }
  return 0;
}
