/* Throughput of each way to reverse-complement DNA, on one core. Run it with:  make bench
 *
 * Every method is checked against the others before it is timed. Short runs are repeated in batches of at
 * least a millisecond, because some systems (macOS among them) have a coarse clock, and the best batch counts. */
#define _POSIX_C_SOURCE 200112L
#include "revcomp.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define SMALL ((size_t)1 << 20) /* bases: 256 KB packed, fits in cache */
#define LARGE ((size_t)1 << 28) /* bases: 64 MB packed, does not       */

typedef void method(const void *in, void *out, size_t n);

static void text(const void *in, void *out, size_t n) { revcomp_ascii((const char *)in, (char *)out, n); }

static void one_base(const void *in, void *out, size_t n) {
  const uint64_t *a = (const uint64_t *)in;
  uint64_t *b = (uint64_t *)out;
  memset(b, 0, n / 4);
  for (size_t i = 0; i < n; i++) {
    const size_t j = n - 1 - i;
    b[i / 32] |= (3 - ((a[j / 32] >> (2 * (j % 32))) & 3)) << (2 * (i % 32));
  }
}

/* n is a multiple of 32 in the two loops below. The empty asm statement hides x from the vectoriser. */
static void words(const void *in, void *out, size_t n) {
  const uint64_t *a = (const uint64_t *)in;
  uint64_t *b = (uint64_t *)out;
  const size_t count = n / 32;
  for (size_t i = 0; i < count; i++) {
    uint64_t x = a[i];
    __asm__ volatile("" : "+r"(x));
    b[count - 1 - i] = revcomp64(x);
  }
}

static void words_auto(const void *in, void *out, size_t n) {
  const uint64_t *a = (const uint64_t *)in;
  uint64_t *b = (uint64_t *)out;
  const size_t count = n / 32;
  for (size_t i = 0; i < count; i++) b[count - 1 - i] = revcomp64(a[i]);
}

static void packed(const void *in, void *out, size_t n) { revcomp_packed((const uint8_t *)in, (uint8_t *)out, n); }

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

/* Runs f `reps` times and returns the seconds taken. The call goes through a volatile pointer and the
   memory is marked as used, so the compiler cannot drop or merge the runs. */
static double batch(method *f, const void *in, void *out, size_t n, size_t reps) {
  method *volatile call = f;
  const double start = now();
  for (size_t r = 0; r < reps; r++) {
    call(in, out, n);
    __asm__ volatile("" : : "r"(out) : "memory");
  }
  return now() - start;
}

/* Billions of bases per second: the best batch in about half a second. */
static double speed(method *f, const void *in, void *out, size_t n) {
  size_t reps = 1;
  while (batch(f, in, out, n, reps) < 1e-3) reps *= 2;
  double best = 1e30, spent = 0;
  for (int k = 0; k < 5 || spent < 0.5; k++) {
    const double t = batch(f, in, out, n, reps);
    if (t < best) best = t;
    spent += t;
  }
  return (double)n * (double)reps / best / 1e9;
}

static void *get(size_t bytes) {
  void *p = malloc(bytes);
  if (!p) { fprintf(stderr, "out of memory\n"); exit(1); }
  memset(p, 1, bytes);
  return p;
}

int main(void) {
#if defined(REVCOMP_HAVE_AVX512)
  const char *path = "AVX-512BW";
#elif defined(REVCOMP_HAVE_NEON)
  const char *path = "arm64 with RBIT and NEON";
#else
  const char *path = "64-bit words";
#endif
  uint64_t *in = (uint64_t *)get(LARGE / 4), *out = (uint64_t *)get(LARGE / 4), *ref = (uint64_t *)get(SMALL / 4);
  char *seq = (char *)get(SMALL), *rc = (char *)get(SMALL);
  uint64_t x = 0x9E3779B97F4A7C15ull;
  for (size_t i = 0; i < LARGE / 32; i++) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; in[i] = x; }
  revcomp_unpack((const uint8_t *)in, SMALL, seq);

  /* all five must agree */
  text(seq, rc, SMALL);
  revcomp_pack(rc, SMALL, (uint8_t *)ref);
  method *const check[] = {one_base, words, words_auto, packed};
  for (size_t i = 0; i < 4; i++) {
    memset(out, 0, SMALL / 4);
    check[i](in, out, SMALL);
    if (memcmp(out, ref, SMALL / 4)) { fprintf(stderr, "method %d gives a wrong answer\n", (int)i); return 1; }
  }

#if defined(__VERSION__)
  printf("compiler: %s\n", __VERSION__);
#endif
  printf("revcomp_packed uses: %s\n\n", path);
  printf("In cache, 2^20 bases                       billion bases/s\n");
  printf("  text, revcomp_ascii                      %8.2f\n", speed(text, seq, rc, SMALL));
  printf("  packed, one base at a time               %8.2f\n", speed(one_base, in, out, SMALL));
  printf("  packed, revcomp64 loop, not vectorised   %8.1f\n", speed(words, in, out, SMALL));
  printf("  packed, revcomp64 loop, compiler's best  %8.1f\n", speed(words_auto, in, out, SMALL));
  printf("  packed, revcomp_packed                   %8.1f\n", speed(packed, in, out, SMALL));
  printf("  packed, revcomp_packed, 2^20 - 1 bases   %8.1f\n", speed(packed, in, out, SMALL - 1));
  printf("\nOut of cache, 2^28 bases\n");
  printf("  packed, revcomp64 loop, not vectorised   %8.1f\n", speed(words, in, out, LARGE));
  printf("  packed, revcomp64 loop, compiler's best  %8.1f\n", speed(words_auto, in, out, LARGE));
  printf("  packed, revcomp_packed                   %8.1f\n", speed(packed, in, out, LARGE));

  free(in); free(out); free(ref); free(seq); free(rc);
  return 0;
}
