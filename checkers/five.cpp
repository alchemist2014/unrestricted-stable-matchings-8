#include <algorithm>
#include <array>
#include <iostream>
#include <set>
#include <vector>
using Row = std::array<int, 5>;
struct Cycle {
  std::vector<int> men;
  int support;
};
struct Cut {
  int mask, men, women, size, pairs;
};
std::vector<Cycle> cycles;
int pred[10], worker[10], woman[10];
std::set<std::array<int, 7>> signatures;
int pop(int x) { return __builtin_popcount(unsigned(x)); }
Cut data(int mask) {
  int men = 0, women = 0, p = 0;
  for (int s = mask; s; s &= s - 1) {
    int i = __builtin_ctz(unsigned(s));
    men |= worker[i];
    women |= woman[i];
    p += pop(mask & ((1 << i) - 1) & ~pred[i]);
  }
  return {mask, men, women, pop(mask), p};
}
void inspect(int n, int p, const std::vector<int> &ideals) {
  std::vector<Cut> low, high;
  for (int mask : ideals) {
    auto a = data(mask), b = data(((1 << n) - 1) ^ mask);
    if (pop(a.men) <= 4 && pop(a.women) <= 4)
      low.push_back(a);
    if (pop(b.men) <= 4 && pop(b.women) <= 4)
      high.push_back(b);
  }
  for (auto a : low)
    for (auto b : high) {
      if ((31 ^ a.women) == (31 ^ b.women) && pop(a.women) == 4)
        continue;
      auto c = data(a.mask & b.mask);
      if (pop(c.men) <= 3 && pop(c.women) <= 3)
        signatures.insert({n, p, a.size, a.pairs, b.size, b.pairs, c.size});
    }
}
void dfs(Row hold, Row seen, Row last, int n, int pairs,
         const std::vector<int> &ideals) {
  inspect(n, pairs, ideals);
  for (const auto &c : cycles) {
    if (!n) {
      bool canonical = true;
      for (unsigned i = 0; i < c.men.size(); i++)
        canonical &= c.men[i] == int(i);
      if (!canonical)
        continue;
    }
    bool skip = false;
    for (int j = n - 1; j >= 0 && !(worker[j] & c.support); --j)
      if (worker[j] > c.support)
        skip = true;
    if (skip)
      continue;
    Row next = hold, used = seen, newlast = last;
    int past = 0, ws = 0;
    for (unsigned i = 0; i < c.men.size(); ++i) {
      int m = c.men[i], w = hold[c.men[(i + 1) % c.men.size()]];
      if (seen[m] & (1 << w)) {
        skip = true;
        break;
      }
      next[m] = w;
      used[m] |= 1 << w;
      past |= last[m];
      ws |= 1 << w;
    }
    if (skip)
      continue;
    worker[n] = c.support;
    woman[n] = ws;
    pred[n] = past;
    for (int m : c.men)
      newlast[m] = past | (1 << n);
    std::vector<int> prog = ideals;
    for (int I : ideals)
      if ((past & I) == past)
        prog.push_back(I | (1 << n));
    dfs(next, used, newlast, n + 1, pairs + n - pop(past), prog);
  }
}
int main() {
  for (int mask = 1; mask < 32; mask++) {
    std::vector<int> a;
    for (int i = 0; i < 5; i++)
      if (mask >> i & 1)
        a.push_back(i);
    if (a.size() >= 2)
      do {
        cycles.push_back({a, mask});
      } while (std::next_permutation(a.begin() + 1, a.end()));
  }
  dfs({0, 1, 2, 3, 4}, {1, 2, 4, 8, 16}, {}, 0, 0, {0});
  for (auto a : signatures) {
    for (auto v : a)
      std::cout << v << " ";
    std::cout << "\n";
  }
}
