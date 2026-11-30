#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <vector>
using Row = std::array<int, 6>;
struct Cycle {
  std::vector<int> men;
  int support;
};

std::vector<Cycle> cycles;
int pred[15], worker[15], woman[15];

constexpr int labels = 6, max_pairs = 27, max_triples = 7;
constexpr int block_bits = 11 * 8 * 11 * 8 * 7 * 4;
constexpr int blocks = (block_bits + 63) / 64;
std::vector<std::uint64_t> signatures[(16 * 28 * 8)];
int extra = 0, first_size = 0, min_extra = 0;
int pop(int x) { return __builtin_popcount(unsigned(x)); }
struct Info {
  unsigned char men, women, sz, p;
};
Info tab[1 << 15];
std::uint64_t mark[1 << 15], epoch = 0;
Info info(int mask) {
  if (mark[mask] == epoch)
    return tab[mask];
  const int j = 31 - __builtin_clz(unsigned(mask));
  int rest = mask ^ (1 << j);
  auto v = info(rest);
  v.men |= worker[j];
  v.women |= woman[j];
  ++v.sz;
  v.p += pop(rest & ~pred[j]);
  tab[mask] = v;
  mark[mask] = epoch;
  return v;
}
void inspect(int n, int p, const std::vector<int> &ideals) {
  ++epoch;
  mark[0] = epoch;
  tab[0] = {};
  int t = 0;
  for (int i = 0; i < n; i++)
    t += info(((1 << i) - 1) & ~pred[i]).p;
  if (p > 27 || t > 7)
    std::abort();
  auto &bits = signatures[(n * 28 + p) * 8 + t];
  if (bits.empty())
    bits.resize(blocks, 0);
  struct Option {
    int mask;
    Info data;
  };
  std::array<Option, 128> low, high;
  unsigned nl = 0, nh = 0;
  for (int mask : ideals) {
    int comp = ((1 << n) - 1) ^ mask;
    auto a = info(mask), b = info(comp);
    if (a.men != 63 && a.women != 63) {
      assert(nl < low.size());
      low[nl++] = {mask, a};
    }
    if (b.men != 63 && b.women != 63) {
      assert(nh < high.size());
      high[nh++] = {comp, b};
    }
  }
  for (unsigned i = 0; i < nl; i++) {
    auto [am, a] = low[i];
    int left = (a.sz * 8 + a.p) * 11;
    for (unsigned j = 0; j < nh; j++) {
      auto [bm, b] = high[j];
      if (a.women == b.women && pop(a.women) == 5)
        continue;
      auto c = info(am & bm);
      if (pop(c.men) <= 4 && pop(c.women) <= 4) {
        if (a.sz > 10 || b.sz > 10 || a.p > 7 || b.p > 7 || c.sz > 6 || c.p > 3)
          std::abort();
        int index = (((left + b.sz) * 8 + b.p) * 7 + c.sz) * 4 + c.p;
        bits[index / 64] |= std::uint64_t(1) << (index % 64);
      }
    }
  }
}
// Select the smallest oriented cycle in each orbit of the prefix stabilizer.
std::vector<std::vector<int>> images, groups;
std::map<std::vector<int>, int> group_index;
std::map<std::pair<int, int>, int> refined;
int stabilize(int group, int cycle) {
  if (!group)
    return 0;
  auto key = std::make_pair(group, cycle);
  auto hit = refined.find(key);
  if (hit != refined.end())
    return hit->second;
  std::vector<int> fixing;
  for (int g : groups[group]) {
    int image = images[g][cycle];
    if (image < cycle)
      return refined[key] = -1;
    if (image == cycle)
      fixing.push_back(g);
  }
  if (fixing.size() == 1)
    return refined[key] = 0;
  auto entry = group_index.emplace(fixing, groups.size());
  if (entry.second)
    groups.push_back(fixing);
  return refined[key] = entry.first->second;
}
using Bits = std::array<std::uint64_t, 7>;
Bits legal_size[7], bad[6][64];
void initialize() {
  std::map<std::vector<int>, int> serial;
  for (unsigned i = 0; i < cycles.size(); ++i) {
    const auto &c = cycles[i];
    serial[c.men] = i;
    for (int ex = int(c.men.size()) - 2; ex <= 6; ++ex)
      legal_size[ex][i / 64] |= std::uint64_t(1) << (i % 64);
    for (unsigned j = 0; j < c.men.size(); ++j) {
      int x = c.men[j], y = c.men[(j + 1) % c.men.size()];
      for (int mask = 0; mask < 64; ++mask)
        if (mask & (1 << y))
          bad[x][mask][i / 64] |= std::uint64_t(1) << (i % 64);
    }
  }
  Row perm{0, 1, 2, 3, 4, 5};
  std::vector<int> all;
  do {
    std::vector<int> image;
    for (auto cycle : cycles) {
      for (int &x : cycle.men)
        x = perm[x];
      std::rotate(cycle.men.begin(),
                  std::min_element(cycle.men.begin(), cycle.men.end()),
                  cycle.men.end());
      image.push_back(serial.at(cycle.men));
    }
    all.push_back(images.size());
    images.push_back(image);
  } while (std::next_permutation(perm.begin(), perm.end()));
  groups = {{}, all};
  group_index[all] = 1;
}
void dfs(Row hold, Row seen, Row last, int n, int pairs,
         const std::vector<int> &ideals, int spare, int symmetry) {
  if (extra - spare >= min_extra)
    inspect(n, pairs, ideals);
  Bits eligible = legal_size[spare];
  for (int x = 0; x < 6; x++) {
    int mask = 0;
    for (int y = 0; y < 6; y++)
      if (seen[x] & (1 << hold[y]))
        mask |= 1 << y;
    for (unsigned b = 0; b < eligible.size(); b++)
      eligible[b] &= ~bad[x][mask][b];
  }
  for (unsigned block = 0; block < eligible.size(); block++)
    for (auto bits = eligible[block]; bits; bits &= bits - 1) {
      int id = 64 * block + __builtin_ctzll(bits);
      const auto &c = cycles[id];
      if (!n && first_size && int(c.men.size()) != first_size)
        continue;
      int subgroup = stabilize(symmetry, id);
      if (subgroup < 0)
        continue;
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
      assert(!skip);
      worker[n] = c.support;
      woman[n] = ws;
      pred[n] = past;
      for (int m : c.men)
        newlast[m] = past | (1 << n);
      std::vector<int> prog = ideals;
      for (int I : ideals)
        if ((past & I) == past)
          prog.push_back(I | (1 << n));
      dfs(next, used, newlast, n + 1, pairs + n - pop(past), prog,
          spare - (int(c.men.size()) - 2), subgroup);
    }
}
int main(int argc, char **argv) {
  if (argc >= 2)
    extra = std::atoi(argv[1]);
  if (argc >= 3)
    first_size = std::atoi(argv[2]);
  if (argc >= 4)
    min_extra = std::atoi(argv[3]);
  for (int mask = 1; mask < 64; mask++) {
    std::vector<int> a;
    for (int i = 0; i < 6; i++)
      if (mask >> i & 1)
        a.push_back(i);
    if (a.size() >= 2 && int(a.size()) <= 2 + extra)
      do {
        cycles.push_back({a, mask});
      } while (std::next_permutation(a.begin() + 1, a.end()));
  }
  if (extra < 0 || extra > 6)
    return 2;
  initialize();
  dfs({0, 1, 2, 3, 4, 5}, {1, 2, 4, 8, 16, 32}, {}, 0, 0, {0}, extra, 1);
  for (int root = 0; root < 16 * 28 * 8; root++) {
    auto &bs = signatures[root];
    if (bs.empty())
      continue;
    for (int idx = 0; idx < blocks; ++idx)
      for (auto word = bs[idx]; word; word &= word - 1) {
        int v = 64 * idx + __builtin_ctzll(word);
        int cp = v % 4;
        v /= 4;
        int cq = v % 7;
        v /= 7;
        int bp = v % 8;
        v /= 8;
        int bq = v % 11;
        v /= 11;
        int ap = v % 8;
        v /= 8;
        std::cout << root / 224 << ' ' << (root / 8) % 28 << ' ' << root % 8
                  << ' ' << v << ' ' << ap << ' ' << bq << ' ' << bp << ' '
                  << cq << ' ' << cp << '\n';
      }
  }
}
