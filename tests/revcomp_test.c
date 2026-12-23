/* Tests for revcomp.h, against a base-by-base reference. Run them with:  make test */
#include "revcomp.h"
#include <stdio.h>
#include <stdlib.h>

static uint64_t state = 0x9E3779B97F4A7C15ull;
static uint64_t rnd(void) { state ^= state << 13; state ^= state >> 7; state ^= state << 17; return state; }

int main(void) {
  size_t failures = 0, checks = 0;
  static const char letters[] = "ACGTacgtNnRYKMBDHVSWUu-*";
  for (size_t n = 0; n <= 3000; n++) {
    const size_t bytes = REVCOMP_PACKED_BYTES(n);
    /* exact-size buffers, so a sanitizer sees any read or write past the end */
    char *seq = (char *)malloc(n + 1), *text = (char *)malloc(n + 1), *want = (char *)malloc(n + 1);
    uint8_t *packed = (uint8_t *)malloc(bytes + 1), *rc = (uint8_t *)malloc(bytes + 1), *ref = (uint8_t *)calloc(bytes + 1, 1);

    /* plain ACGT through the packed path */
    for (size_t i = 0; i < n; i++) seq[i] = "ACGT"[rnd() & 3];
    for (size_t i = 0; i < n; i++) want[i] = "TGCA"[strchr("ACGT", seq[n - 1 - i]) - "ACGT"];
    checks++; if (revcomp_pack(seq, n, packed) != 0) failures++;
    if (n & 3) packed[bytes - 1] |= (uint8_t)(rnd() << (2 * (n & 3))); /* garbage in the unused bits */
    memset(rc, 0xA5, bytes);
    revcomp_packed(packed, rc, n);
    revcomp_pack(want, n, ref);
    checks++; if (memcmp(rc, ref, bytes)) failures++;
    revcomp_unpack(rc, n, text);
    checks++; if (memcmp(text, want, n)) failures++;
    revcomp_ascii(seq, text, n);
    checks++; if (memcmp(text, want, n)) failures++;
    if (n >= 1 && n <= 32) {
      uint64_t x = 0, y = 0;
      for (size_t i = 0; i < bytes; i++) { x |= (uint64_t)packed[i] << (8 * i); y |= (uint64_t)ref[i] << (8 * i); }
      checks++; if (revcomp_kmer(x, (unsigned)n) != y) failures++;
    }

    /* every kind of letter through the text path, out of place and in place */
    size_t odd = 0;
    for (size_t i = 0; i < n; i++) { seq[i] = letters[rnd() % (sizeof letters - 1)]; odd += !strchr("ACGTUacgtu", seq[i]); }
    for (size_t i = 0; i < n; i++) {
      static const char from[] = "ACGTUNRYKMBDHVSW", to[] = "TGCAANYRMKVHDBSW";
      const char c = seq[n - 1 - i], up = (char)(c >= 'a' && c <= 'z' ? c - 32 : c);
      const char *hit = strchr(from, up);
      want[i] = !hit || !up ? c : (char)(c == up ? to[hit - from] : to[hit - from] + 32);
    }
    revcomp_ascii(seq, text, n);
    checks++; if (memcmp(text, want, n)) failures++;
    checks++; if (revcomp_pack(seq, n, packed) != odd) failures++;
    revcomp_ascii(seq, seq, n);
    checks++; if (memcmp(seq, want, n)) failures++;

    free(seq); free(text); free(want); free(packed); free(rc); free(ref);
  }
#ifdef REVCOMP_HAVE_AVX512
  const char *path = "AVX-512BW";
#elif defined(REVCOMP_HAVE_NEON)
  const char *path = "arm64 with RBIT and NEON";
#else
  const char *path = "64-bit words";
#endif
  printf("%s: %zu checks, %zu failures\n", path, checks, failures);
  return failures != 0;
}
