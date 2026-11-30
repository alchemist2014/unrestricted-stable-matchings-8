// Second enumerator for nine frontier transitions in a no-repeat word.
// First two transitions are reduced by label stabilizers. Every later
// transition order is visited, including commute-equivalent ones.
// Usage: frontier_audit [4|6|8]   (no argument visits all first sizes).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>
using Row = std::array<unsigned char, 8>;
struct State {
  Row hold, mate, seen;
};
struct Cycle {
  int mask;
  Row from;
};

std::vector<Cycle> cycles[256];
std::array<int, 28> masks;
std::array<std::uint64_t, 13> nodes{};
std::map<int, std::uint64_t> hist;
int first_size = 0;

constexpr int goal = 9;
std::array<int, 28> before{}, afterwords{};
int pop(int m) { return __builtin_popcount(unsigned(m)); }
std::vector<Row> permutations;
std::vector<std::vector<int>> groups;
std::map<std::vector<int>, int> group_id;
std::unordered_map<std::uint64_t, int> cache;
const Row identity{0, 1, 2, 3, 4, 5, 6, 7};
int encode(const Row &p) {
  int code = 0;
  for (int x : p)
    code = (code << 3) | x;
  return code;
}
// Preserve a lexicographically least representative and return its stabilizer.
// Simultaneous relabeling acts on a mask by its image and on a bijection
// (a cycle or the pending matching) by conjugation.
int refine(int old, int obj, const Row *perm = nullptr) {
  if (old == 0)
    return 0;
  std::uint64_t key =
      (std::uint64_t(old) << 32) | (perm ? (1u << 24) : 0) | obj;
  if (auto it = cache.find(key); it != cache.end())
    return it->second;
  std::vector<int> fix;
  for (int id : groups[old]) {
    const auto &g = permutations[id];
    int test = 0;
    if (perm) {
      Row image;
      for (int x = 0; x < 8; ++x)
        image[g[x]] = g[(*perm)[x]];
      test = encode(image);
    } else
      for (int bits = obj; bits; bits &= bits - 1)
        test |= 1 << g[__builtin_ctz(unsigned(bits))];
    if (test < obj) {
      cache[key] = -1;
      return -1;
    }
    if (test == obj)
      fix.push_back(id);
  }
  if (fix.size() == 1) {
    cache[key] = 0;
    return 0;
  }
  auto [it, added] = group_id.emplace(fix, (int)groups.size());
  if (added)
    groups.push_back(fix);
  cache[key] = it->second;
  return it->second;
}
using Bits = std::uint32_t;

// Excluding a pivot forbids its entire upper cone. Including it forces
// its lower cone. Each branch is an unconstrained ideal of the remainder.
int ideals(Bits remaining, const std::array<Bits, 28> &below,
           const std::array<Bits, 28> &above) {
  if (!remaining)
    return 1;
  const int low = __builtin_ctz(remaining);
  const int high = 31 - __builtin_clz(remaining);
  const int middle = (low + high) / 2;
  const int pivot = __builtin_ctz(remaining & (~Bits(0) << middle));
  return ideals(remaining & ~above[pivot], below, above) +
         ideals(remaining & ~below[pivot], below, above);
}

void count_leaf(int length, int pre, int post) {
  assert(length + pre + post <= 28);
  std::array<int, 28> word{};
  int n = 0;
  for (int i = pre; i > 0; --i)
    word[n++] = before[i - 1];
  for (int i = 0; i < length; ++i)
    word[n++] = masks[i];
  for (int i = 0; i < post; ++i)
    word[n++] = afterwords[i];
  std::array<Bits, 28> below{}, above{};
  for (int i = 0; i < n; ++i) {
    below[i] = Bits(1) << i;
    for (int j = 0; j < i; ++j)
      if (word[i] & word[j])
        below[i] |= below[j];
    for (Bits s = below[i]; s; s &= s - 1)
      above[__builtin_ctz(s)] |= Bits(1) << i;
  }
  ++hist[ideals((Bits(1) << n) - 1, below, above)];
}
bool apply(State &out, const State &in, const Cycle &c) {
  out = in;
  for (int bits = c.mask; bits; bits &= bits - 1) {
    int x = __builtin_ctz(unsigned(bits)), w = in.hold[c.from[x]], bit = 1 << w;
    if (in.seen[x] & bit)
      return false;
    out.hold[x] = w;
    out.seen[x] |= bit;
  }
  return true;
}
void outside(const State &state, Row start, int budget, int length, int pre,
             int post, bool suffix) {
  count_leaf(length, pre, post);
  if (budget < 2)
    return;
  int free = 0;
  for (int m = 0; m < 8; m++)
    if (state.seen[m] != 255)
      free |= 1 << m;
  for (int sub = free; sub; sub = (sub - 1) & free) {
    int size = pop(sub);
    if (size < 2 || size > budget)
      continue;
    for (const Cycle &c : cycles[sub]) {
      State next;
      if (!suffix) {
        State backwards = state;
        backwards.hold = start;
        if (apply(next, backwards, c)) {
          Row old = next.hold;
          next.hold = state.hold;
          before[pre] = sub;
          outside(next, old, budget - size, length, pre + 1, post, false);
        }
      }
      if (apply(next, state, c)) {
        afterwords[post] = sub;
        outside(next, start, budget - size, length, pre, post + 1, true);
      }
    }
  }
}
void search(const State &, int, int, int, int);
void fresh(const State &mid, int group, int depth, int budget, int length,
           int symmetry) {
  auto match = [&](auto &&rec, State &next, int rest) -> void {
    if (!rest) {
      int sym = refine(symmetry, encode(next.mate), &next.mate);
      if (sym >= 0)
        search(next, depth + 1, budget, length, depth >= 1 ? 0 : sym);
      return;
    }
    int x = __builtin_ctz(unsigned(rest));
    rest ^= 1 << x;
    for (int bits = rest; bits; bits &= bits - 1) {
      int y = __builtin_ctz(unsigned(bits));
      int wx = mid.hold[x], wy = mid.hold[y];
      if ((mid.seen[x] & (1 << wy)) || (mid.seen[y] & (1 << wx)))
        continue;
      next.mate[x] = y;
      next.mate[y] = x;
      next.seen[x] = mid.seen[x] | (1 << wy);
      next.seen[y] = mid.seen[y] | (1 << wx);
      rec(rec, next, rest ^ (1 << y));
    }
  };
  State nextfront = mid;
  match(match, nextfront, group);
  // Every intermediate cycle participant must still receive two different
  // partners from this pool, one now and one in the next pending matching.
  if (budget < 2)
    return;
  int pool = 0, eligible = 0;
  for (int bits = group; bits; bits &= bits - 1)
    pool |= 1 << mid.hold[__builtin_ctz(unsigned(bits))];
  for (int bits = group; bits; bits &= bits - 1) {
    int x = __builtin_ctz(unsigned(bits));
    if (pop(pool & ~mid.seen[x]) >= 2)
      eligible |= 1 << x;
  }
  for (int sub = eligible; sub; sub = (sub - 1) & eligible) {
    int size = pop(sub);
    if (size < 2 || size > budget)
      continue;
    for (const auto &c : cycles[sub]) {
      State next;
      if (apply(next, mid, c)) {
        int sym = refine(symmetry, encode(c.from), &c.from);
        if (sym >= 0) {
          masks[length] = sub;
          fresh(next, group, depth, budget - size, length + 1, sym);
        }
      }
    }
  }
}
void search(const State &st, int depth, int budget, int length, int symmetry) {
  ++nodes[depth];
  if (depth == goal) {
    State after = st;
    int n = length;
    for (int x = 0; x < 8; x++)
      if (x < st.mate[x]) {
        std::swap(after.hold[x], after.hold[st.mate[x]]);
        masks[n++] = (1 << x) | (1 << st.mate[x]);
      }
    outside(after, {0, 1, 2, 3, 4, 5, 6, 7}, budget, n, 0, 0, false);
    return;
  }
  // A pair with an exhausted member remains pending. Each available worker
  // can advance at most once per remaining frontier transition and needs a
  // distinct partner at each advance.
  int room = 0, active = 0;
  for (int x = 0; x < 8; ++x)
    if (st.seen[x] != 255 && st.seen[st.mate[x]] != 255) {
      room += std::min(goal - depth, 8 - pop(st.seen[x]));
      active |= 1 << x;
    }
  if (room < 4 * (goal - depth))
    return;
  std::array<int, 4> pair{};
  int k = 0;
  for (int x = 0; x < 8; ++x)
    if (x < st.mate[x])
      pair[k++] = (1 << x) | (1 << st.mate[x]);
  for (int sel = 1; sel < 16; sel++) {
    int cost = 2 * pop(sel) - 4;
    if (cost < 0 || cost > budget)
      continue;
    int group = 0;
    for (int j = 0; j < 4; j++)
      if (sel >> j & 1)
        group |= pair[j];
    if (group & ~active)
      continue;
    if (!depth && first_size && cost + 4 != first_size)
      continue;
    int sym = refine(symmetry, group);
    if (sym < 0)
      continue;
    State mid = st;
    int n = length;
    for (int j = 0; j < 4; j++)
      if (sel >> j & 1) {
        int x = __builtin_ctz(unsigned(pair[j]));
        std::swap(mid.hold[x], mid.hold[st.mate[x]]);
        masks[n++] = pair[j];
      }
    // The next frontier must reserve an unseen partner for every changed
    // worker.
    int pool = 0;
    for (int bits = group; bits; bits &= bits - 1)
      pool |= 1 << mid.hold[__builtin_ctz(unsigned(bits))];
    bool possible = true;
    for (int bits = group; bits; bits &= bits - 1)
      if (!(pool & ~mid.seen[__builtin_ctz(unsigned(bits))])) {
        possible = false;
        break;
      }
    if (possible)
      fresh(mid, group, depth, budget - cost, n, sym);
  }
}
int main(int argc, char **argv) {
  if (argc > 2)
    return 2;
  if (argc == 2) {
    first_size = std::atoi(argv[1]);
    if (first_size != 4 && first_size != 6 && first_size != 8)
      return 2;
  }
  for (int mask = 1; mask < 256; ++mask) {
    std::vector<int> a;
    for (int x = 0; x < 8; ++x)
      if (mask >> x & 1)
        a.push_back(x);
    if (a.size() < 2 || int(a.size()) > 48 - 4 * goal)
      continue;
    do {
      Row from = identity;
      for (unsigned j = 0; j < a.size(); ++j)
        from[a[j]] = a[(j + 1) % a.size()];
      cycles[mask].push_back({mask, from});
    } while (std::next_permutation(a.begin() + 1, a.end()));
  }
  State st{};
  for (int x = 0; x < 8; x++) {
    st.hold[x] = x;
    st.mate[x] = x ^ 1;
    st.seen[x] = (1 << x) | (1 << (x ^ 1));
  }
  Row labels = identity;
  std::vector<int> ids;
  do {
    bool ok = true;
    for (int x = 0; x < 8; ++x)
      if (labels[x ^ 1] != (labels[x] ^ 1))
        ok = false;
    if (ok) {
      ids.push_back(permutations.size());
      permutations.push_back(labels);
    }
  } while (std::next_permutation(labels.begin(), labels.end()));
  groups.push_back({0});
  groups.push_back(ids);
  group_id[ids] = 1;
  search(st, 0, 48 - 4 * goal, 0, 1);
  for (int d = 0; d <= goal; d++)
    std::cout << nodes[d] << " ";
  std::cout << "\n";
  std::uint64_t sum = 0;
  for (const auto &entry : hist)
    sum += entry.second;
  if (hist.empty())
    return 1;
  std::cout << "first " << first_size << " words " << sum << " minimum "
            << hist.begin()->first << " maximum " << hist.rbegin()->first
            << " maximizers " << hist.rbegin()->second << "\n";
}
