#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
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
std::array<int, 12> changed{};
std::array<std::uint64_t, 13> nodes{};
std::array<std::uint64_t, 512> hist{};
int first_size = 0;
int goal;
std::array<int, 28> before{}, afterwords{};
int pop(int m) { return __builtin_popcount(unsigned(m)); }
void count_leaf(int length, int pre, int post) {
  // Count each antichain by its latest event, including the empty antichain.
  int last[8]{}, inc[28], score = 1, index = 0;
  auto add = [&](int move) {
    int pred = 0;
    for (int s = move; s; s &= s - 1)
      pred |= last[__builtin_ctz(unsigned(s))];
    inc[index] = ((1 << index) - 1) ^ pred;
    for (int s = move; s; s &= s - 1)
      last[__builtin_ctz(unsigned(s))] = pred | (1 << index);
    score += 1 + pop(inc[index]);
    for (int s = inc[index]; s; s &= s - 1) {
      int j = __builtin_ctz(unsigned(s));
      int both = inc[index] & inc[j];
      score += pop(both);
      for (int t = both; t; t &= t - 1)
        score += pop(both & inc[__builtin_ctz(unsigned(t))]);
    }
    ++index;
  };
  for (int i = pre; i-- > 0;)
    add(before[i]);
  for (int i = 0; i < length; i++)
    add(masks[i]);
  for (int i = 0; i < post; i++)
    add(afterwords[i]);
  assert(score < (int)hist.size());
  hist[score]++;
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
void search(const State &, int, int, int);
void fresh(const State &mid, int group, int depth, int budget, int length) {
  auto match = [&](auto &&rec, State &next, int rest) -> void {
    if (!rest) {
      search(next, depth + 1, budget, length);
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
  if (budget < 2)
    return;
  for (int sub = group; sub; sub = (sub - 1) & group) {
    int size = pop(sub);
    if (size < 2 || size > budget)
      continue;
    for (const auto &c : cycles[sub]) {
      State next;
      if (apply(next, mid, c)) {
        masks[length] = sub;
        fresh(next, group, depth, budget - size, length + 1);
      }
    }
  }
}
void search(const State &st, int depth, int budget, int length) {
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
    if (!depth && (group != (1 << (cost + 4)) - 1 ||
                   (first_size && cost + 4 != first_size)))
      continue;
    bool redundant = false;
    for (int j = depth - 1; j >= 0 && !(group & changed[j]); --j)
      if (changed[j] > group) {
        redundant = true;
        break;
      }
    if (redundant)
      continue;
    changed[depth] = group;
    State mid = st;
    int n = length;
    for (int j = 0; j < 4; j++)
      if (sel >> j & 1) {
        int x = __builtin_ctz(unsigned(pair[j]));
        std::swap(mid.hold[x], mid.hold[st.mate[x]]);
        masks[n++] = pair[j];
      }
    fresh(mid, group, depth, budget - cost, n);
  }
}
int main(int argc, char **argv) {
  goal = 9;
  first_size = argc == 2 ? std::atoi(argv[1]) : 0;
  if (argc > 2 ||
      (first_size && first_size != 4 && first_size != 6 && first_size != 8))
    return 2;
  for (int mask = 1; mask < 256; ++mask) {

    std::vector<int> a;
    for (int x = 0; x < 8; ++x)
      if (mask >> x & 1)
        a.push_back(x);
    if (a.size() < 2 || int(a.size()) > 48 - 4 * goal)
      continue;
    do {
      Row from{};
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
  search(st, 0, 48 - 4 * goal, 0);
  for (int d = 0; d <= goal; d++)
    std::cout << nodes[d] << " ";
  std::cout << "\n";
  std::uint64_t sum = 0;
  int best = 0;
  for (int i = 0; i < (int)hist.size(); ++i)
    if (hist[i]) {
      sum += hist[i];
      best = i;
    }
  std::cout << "words " << sum << " maximum " << best << "\n";
}
