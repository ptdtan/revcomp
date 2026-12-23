// The reverse complement written out as linear algebra over GF(2), using NTL (https://libntl.org).
//
// NTL is not the fast path. It is the independent witness: it knows nothing about masks, shifts or
// instruction sets, so when its answer and revcomp.h's agree on a new chip, the port is right.
//
//   make test-ntl
#include "revcomp.h"

#include <NTL/mat_GF2.h>
#include <NTL/vec_GF2.h>

#include <cstdio>
#include <vector>

using namespace NTL;

int main() {
  long failures = 0, checks = 0;

  // 1. One byte holds four bases, and its reverse complement is the affine map y = A·x + b:
  //    output bit i reads input bit i XOR 6 (the reverse), and b is all ones (the complement).
  mat_GF2 A;
  A.SetDims(8, 8);
  vec_GF2 b;
  b.SetLength(8);
  for (long i = 0; i < 8; i++) {
    A.put(i, i ^ 6, 1);
    b.put(i, 1);
  }
  for (long byte = 0; byte < 256; byte++) {
    vec_GF2 x, y;
    x.SetLength(8);
    for (long i = 0; i < 8; i++) x.put(i, (byte >> i) & 1);
    mul(y, A, x);
    y += b;
    unsigned long got = 0;
    for (long i = 0; i < 8; i++) got |= (unsigned long)IsOne(y.get(i)) << i;
    checks++;
    if (got != revcomp_kmer((uint64_t)byte, 4)) failures++;
  }

  // 2. Whole sequences. A sequence of n bases is a vector of 2n bits. NTL reverses the vector end for end,
  //    which also swaps the two bits of every base, so they are swapped back before the ones are added.
  unsigned long long state = 0x9E3779B97F4A7C15ull;
  for (long n = 0; n <= 1500; n++) {
    std::vector<uint8_t> packed(REVCOMP_PACKED_BYTES(n) + 1), fast(REVCOMP_PACKED_BYTES(n) + 1);
    vec_GF2 v, turned, ones;
    v.SetLength(2 * n);
    ones.SetLength(2 * n);
    for (long i = 0; i < n; i++) {
      state ^= state << 13; state ^= state >> 7; state ^= state << 17;
      const long base = (long)(state & 3);
      packed[i / 4] |= (uint8_t)(base << (2 * (i % 4)));
      v.put(2 * i, base & 1);
      v.put(2 * i + 1, base >> 1);
    }
    for (long i = 0; i < 2 * n; i++) ones.put(i, 1);
    reverse(turned, v);
    for (long i = 0; i < n; i++) {
      const long low = IsOne(turned.get(2 * i)), high = IsOne(turned.get(2 * i + 1));
      turned.put(2 * i, high);
      turned.put(2 * i + 1, low);
    }
    turned += ones;

    revcomp_packed(packed.data(), fast.data(), (size_t)n);
    bool same = true;
    for (long i = 0; i < n && same; i++) {
      const long want = IsOne(turned.get(2 * i)) | (IsOne(turned.get(2 * i + 1)) << 1);
      same = ((fast[i / 4] >> (2 * (i % 4))) & 3) == want;
    }
    checks++;
    if (!same) failures++;
  }

  std::printf("NTL agrees with revcomp.h on %ld of %ld checks\n", checks - failures, checks);
  return failures != 0;
}
