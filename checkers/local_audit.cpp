// Replay local spectra with permutations of simultaneous moves. Each nontrivial
// cycle at height h > 1 must meet a cycle at height h-1. Relabel whole layers
// by conjugacy, using only relabelings that fixed all the preceding layers.
// Usage: local_audit workers [sum_of_cycle_lengths_minus_two_per_cycle].
// Sorted signatures go to stdout. Search counts go to stderr.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>

using Row = std::array<int, 6>;
int workers, full, budget;
int bit(int i) { return 1 << i; }
int size(int s) { return __builtin_popcount(static_cast<unsigned>(s)); }
int first(int s) { return __builtin_ctz(static_cast<unsigned>(s)); }

struct Layer {
  Row source;
  std::vector<int> cycles;
  int support = 0, excess = 0;
};
std::vector<Layer> layers;
std::map<Row, int> number;
std::vector<std::vector<int>> conjugate;
std::vector<std::vector<int>> continuations[64];
struct OrbitChoice {
  int layer;
  std::vector<int> stabilizer;
};
std::map<std::vector<int>, std::vector<OrbitChoice>> orbit_cache;

void prepare() {
  Row r{};
  std::iota(r.begin(), r.end(), 0);
  do {
    Layer l{r, {}};
    for (int i = 0; i < workers; ++i) {
      if (r[i] == i || (l.support & bit(i)))
        continue;
      int j = i, cycle = 0;
      do {
        cycle |= bit(j);
        j = r[j];
      } while (j != i);
      l.cycles.push_back(cycle);
      l.support |= cycle;
      l.excess += size(cycle) - 2;
    }
    number[r] = layers.size();
    layers.push_back(l);
  } while (std::next_permutation(r.begin(), r.begin() + workers));
  conjugate.resize(layers.size(), std::vector<int>(layers.size()));
  for (int g = 0; g < int(layers.size()); ++g) {
    const Row &rename = layers[g].source;
    for (int j = 0; j < int(layers.size()); ++j) {
      Row image = layers[j].source;
      for (int i = 0; i < workers; ++i)
        image[rename[i]] = rename[layers[j].source[i]];
      conjugate[g][j] = number.at(image);
    }
  }
  for (int prev = 0; prev <= full; ++prev) {
    continuations[prev].resize(budget + 1);
    for (int j = 1; j < int(layers.size()); ++j) {
      const Layer &l = layers[j];
      if (std::any_of(l.cycles.begin(), l.cycles.end(),
                      [prev](int c) { return !(prev & c); }))
        continue;
      for (int spare = l.excess; spare <= budget; ++spare)
        continuations[prev][spare].push_back(j);
    }
  }
}

const std::vector<OrbitChoice> &orbit_choices(const std::vector<int> &group) {
  auto [it, inserted] = orbit_cache.try_emplace(group);
  if (inserted) {
    for (int j = 1; j < int(layers.size()); ++j) {
      bool minimal = true;
      std::vector<int> fix;
      for (int g : group) {
        if (conjugate[g][j] < j) {
          minimal = false;
          break;
        }
        if (conjugate[g][j] == j)
          fix.push_back(g);
      }
      if (minimal)
        it->second.push_back({j, fix});
    }
  }
  return it->second;
}

struct Event {
  int men, women, below, incomparable;
};
std::array<Event, 15> events;
struct Cut {
  int men = 0, women = 0, points = 0, pairs = 0;
};
struct Option {
  int mask;
  Cut cut;
};
std::array<Cut, (1 << 15)> memo;
std::array<std::uint64_t, (1 << 15)> stamp;
std::uint64_t visits = 0;
std::array<std::uint64_t, 16> by_length{};
Cut describe(int mask) {
  if (stamp[mask] == visits)
    return memo[mask];
  int i = 31 - __builtin_clz(static_cast<unsigned>(mask));
  int rest = mask ^ bit(i);
  Cut c = describe(rest);
  c.men |= events[i].men;
  c.women |= events[i].women;
  ++c.points;
  c.pairs += size(rest & events[i].incomparable);
  stamp[mask] = visits;
  return memo[mask] = c;
}
// Encode rows by fixed radices; only blocks actually visited occupy memory.
constexpr int block_entries = 11 * 8 * 11 * 8 * 7 * 4;
using Block = std::vector<std::uint64_t>;
std::array<Block, 16 * 28 * 8> spectra;
void inspect(int length) {
  ++visits;
  ++by_length[length];
  stamp[0] = visits;
  const int all = bit(length) - 1;
  std::vector<Option> lower, upper;
  auto add_cut = [&](int ideal) {
    Cut a = describe(ideal), b = describe(all ^ ideal);
    if (a.men != full && a.women != full)
      lower.push_back({ideal, a});
    if (b.men != full && b.women != full)
      upper.push_back({all ^ ideal, b});
  };
  // Every ideal is the union of the principal ideals below its maximal
  // antichain. There are at most floor(workers/2) maximal elements.
  int pairs = 0, triples = 0;
  add_cut(0);
  for (int i = 0; i < length; ++i) {
    add_cut(events[i].below);
    for (int js = events[i].incomparable; js; js &= js - 1) {
      int j = first(js), ij = events[i].below | events[j].below;
      ++pairs;
      add_cut(ij);
      for (int ks = events[i].incomparable & events[j].incomparable; ks;
           ks &= ks - 1) {
        ++triples;
        add_cut(ij | events[first(ks)].below);
      }
    }
  }
  if (pairs >= 28 || triples >= 8)
    std::abort();
  auto &block = spectra[(length * 28 + pairs) * 8 + triples];
  if (block.empty())
    block.resize((block_entries + 63) / 64);
  for (const auto &lo : lower)
    for (const auto &hi : upper) {
      if (lo.cut.women == hi.cut.women && size(lo.cut.women) == workers - 1)
        continue;
      Cut c = describe(lo.mask & hi.mask);
      if (size(c.men) > workers - 2 || size(c.women) > workers - 2)
        continue;
      if (lo.cut.points > 10 || lo.cut.pairs > 7 || hi.cut.points > 10 ||
          hi.cut.pairs > 7 || c.points > 6 || c.pairs > 3)
        std::abort();
      int idx =
          ((((lo.cut.points * 8 + lo.cut.pairs) * 11 + hi.cut.points) * 8 +
            hi.cut.pairs) *
               7 +
           c.points) *
              4 +
          c.pairs;
      block[idx / 64] |= std::uint64_t(1) << (idx % 64);
    }
}

void extend(const Row &hold, const Row &seen, int prev, int length, int spare,
            const std::vector<int> &stabilizer) {
  inspect(length);
  auto attempt = [&](const Layer &l, const std::vector<int> &nextgroup) {
    Row next = hold, used = seen;
    for (int s = l.support; s; s &= s - 1) {
      int i = first(s), w = hold[l.source[i]];
      if (seen[i] & bit(w))
        return;
      next[i] = w;
      used[i] |= bit(w);
    }
    int n = length;
    for (int cycle : l.cycles) {
      int women = 0, below = bit(n);
      for (int s = cycle; s; s &= s - 1)
        women |= bit(next[first(s)]);
      for (int j = 0; j < length; ++j)
        if (events[j].men & cycle)
          below |= events[j].below;
      events[n] = {cycle, women, below, (bit(n) - 1) & ~below};
      ++n;
    }
    extend(next, used, l.support, n, spare - l.excess, nextgroup);
  };
  if (stabilizer.size() == 1) {
    for (int j : continuations[prev][spare])
      attempt(layers[j], stabilizer);
  } else {
    for (const auto &choice : orbit_choices(stabilizer)) {
      const Layer &l = layers[choice.layer];
      if (l.excess > spare ||
          std::any_of(l.cycles.begin(), l.cycles.end(),
                      [prev](int c) { return !(c & prev); }))
        continue;
      attempt(l, choice.stabilizer);
    }
  }
}
void print() {
  for (int root = 0; root < int(spectra.size()); ++root) {
    const auto &block = spectra[root];
    for (int i = 0; i < int(block.size()); ++i)
      for (auto s = block[i]; s; s &= s - 1) {
        int v = 64 * i + __builtin_ctzll(s), cp = v % 4;
        v /= 4;
        int cq = v % 7;
        v /= 7;
        int bp = v % 8;
        v /= 8;
        int bq = v % 11;
        v /= 11;
        int ap = v % 8;
        v /= 8;
        std::cout << root / 224 << ' ' << (root / 8) % 28 << ' ';
        if (workers == 6)
          std::cout << root % 8 << ' ';
        std::cout << v << ' ' << ap << ' ' << bq << ' ' << bp << ' ' << cq;
        if (workers == 6)
          std::cout << ' ' << cp;
        std::cout << '\n';
      }
  }
}
int main(int argc, char **argv) {
  if (argc < 2 || argc > 3)
    return 2;
  workers = std::atoi(argv[1]);
  if (workers != 5 && workers != 6)
    return 2;
  budget = argc == 3 ? std::atoi(argv[2]) : workers * (workers - 1);
  if (budget < 0 || budget > workers * (workers - 1))
    return 2;
  full = bit(workers) - 1;
  prepare();
  Row hold{}, seen{};
  std::iota(hold.begin(), hold.end(), 0);
  for (int i = 0; i < workers; ++i)
    seen[i] = bit(i);
  std::vector<int> group(layers.size());
  std::iota(group.begin(), group.end(), 0);
  extend(hold, seen, full, 0, budget, group);
  print();
  std::cerr << "History orbits " << visits << ", by event count";
  for (int i = 0; i <= workers * (workers - 1) / 2; ++i)
    std::cerr << ' ' << by_length[i];
  std::cerr << '\n';
}
