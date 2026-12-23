/*
 * revcomp.h: reverse complement of DNA, as a bit reversal and a NOT.
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 ptdtan. Full license text at the end of this file.
 *
 * A single header, C99 or C++. Include it and call the functions; there is
 * nothing to link. Two kinds of input are supported:
 *
 *   1. Text, one character per base (const char *):
 *
 *        revcomp_ascii(seq, out, n);        // any IUPAC letter, case is kept
 *        revcomp_ascii(seq, seq, n);        // in place
 *
 *   2. Packed, two bits per base (const uint8_t *), which is the fast path:
 *
 *        uint8_t *packed = malloc(REVCOMP_PACKED_BYTES(n));
 *        uint8_t *rc     = malloc(REVCOMP_PACKED_BYTES(n));
 *        revcomp_pack(seq, n, packed);      // text  -> packed
 *        revcomp_packed(packed, rc, n);     // the reverse complement
 *        revcomp_unpack(rc, n, out);        // packed -> text
 *
 *      and for one k-mer of up to 32 bases held in a 64-bit integer:
 *
 *        uint64_t rc = revcomp_kmer(kmer, k);
 *
 * The packed format: A = 00, C = 01, G = 10, T = 11. Base i lives in byte
 * i / 4, at bits 2 * (i % 4), so the first base is the lowest two bits of the
 * first byte. A sequence of n bases takes REVCOMP_PACKED_BYTES(n) bytes. On a
 * little-endian machine this is the same layout as an array of uint64_t with
 * 32 bases to a word, so such an array can be passed with a cast.
 *
 * The length n is always a number of bases, never bytes, and can be anything
 * a size_t holds. No function allocates, and none writes a terminating NUL.
 *
 * Speed: revcomp_packed uses 64-bit words everywhere. Built with AVX-512BW
 * enabled (for example -march=native or -mavx512bw) it handles 256 bases per
 * step. The choice is made when you compile, not when you run: a binary built
 * with those flags needs a CPU that has them.
 *
 * On arm64 (Apple silicon, Graviton, Ampere, Raspberry Pi 4 and later) no flags
 * are needed. The bit-reversal instruction RBIT and the NEON registers are part
 * of every arm64 chip, so a plain  cc -O2  build uses RBIT for single words and
 * NEON for 64 bases per step.
 *
 * Define REVCOMP_NO_SIMD before including to force the plain 64-bit code.
 */
#ifndef REVCOMP_H
#define REVCOMP_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>

#if defined(__AVX512BW__) && !defined(REVCOMP_NO_SIMD)
#include <immintrin.h>
#define REVCOMP_HAVE_AVX512 1
#endif
#if defined(__aarch64__) && (defined(__GNUC__) || defined(__clang__)) && !defined(REVCOMP_NO_SIMD) && \
    defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
#include <arm_acle.h>
#include <arm_neon.h>
#define REVCOMP_HAVE_NEON 1
#endif
#if defined(_MSC_VER) && !defined(__clang__)
#include <stdlib.h>
#endif

/* Bytes needed to hold n bases in the packed format. */
#define REVCOMP_PACKED_BYTES(n) (((size_t)(n) + 3) / 4)

/* ── One word ─────────────────────────────────────────────────────────────── */

static inline uint64_t revcomp__bswap64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_bswap64(x);
#elif defined(_MSC_VER)
  return _byteswap_uint64(x);
#else
  x = ((x >> 8) & 0x00FF00FF00FF00FFull) | ((x & 0x00FF00FF00FF00FFull) << 8);
  x = ((x >> 16) & 0x0000FFFF0000FFFFull) | ((x & 0x0000FFFF0000FFFFull) << 16);
  return (x >> 32) | (x << 32);
#endif
}

/* Reverse complement of 32 bases packed in one word, first base in the lowest two bits. */
static inline uint64_t revcomp64(uint64_t x) {
#ifdef REVCOMP_HAVE_NEON
  /* arm64 reverses all 64 bits in one instruction. That is one swap too many, because it also exchanges
     the two bits inside each base, so the round that x86 leaves out is used here to put them back. */
  x = __rbitll(x);                                                             /* RBIT         */
  x = ((x >> 1) & 0x5555555555555555ull) | ((x & 0x5555555555555555ull) << 1); /* swap bits    */
  return ~x;                                                                   /* complement   */
#else
  x = ((x >> 2) & 0x3333333333333333ull) | ((x & 0x3333333333333333ull) << 2); /* swap bases   */
  x = ((x >> 4) & 0x0F0F0F0F0F0F0F0Full) | ((x & 0x0F0F0F0F0F0F0F0Full) << 4); /* swap nibbles */
  x = revcomp__bswap64(x);                                                     /* swap bytes   */
  return ~x;                                                                   /* complement   */
#endif
}

/* Reverse complement of a k-mer in the low 2k bits of x, for k from 1 to 32. Bits above 2k are ignored. */
static inline uint64_t revcomp_kmer(uint64_t x, unsigned k) { return revcomp64(x) >> (64 - 2 * k); }

/* ── Packed sequences of any length ───────────────────────────────────────── */

/* Eight bytes as a word, lowest byte first, whatever the machine's byte order or the pointer's alignment. */
static inline uint64_t revcomp__load64(const uint8_t *p) {
  uint64_t x;
  memcpy(&x, p, 8);
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
  x = revcomp__bswap64(x);
#endif
  return x;
}
static inline void revcomp__store64(uint8_t *p, uint64_t x) {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
  x = revcomp__bswap64(x);
#endif
  memcpy(p, &x, 8);
}

#ifdef REVCOMP_HAVE_AVX512
/* Reverse complement of 256 bases in one register. */
static inline __m512i revcomp__512(__m512i v) {
  const __m512i low4 = _mm512_set1_epi8(0x0F);
  /* table[n] = reverse complement of nibble n */
  const __m512i table = _mm512_broadcast_i32x4(
      _mm_setr_epi8(0xF, 0xB, 0x7, 0x3, 0xE, 0xA, 0x6, 0x2, 0xD, 0x9, 0x5, 0x1, 0xC, 0x8, 0x4, 0x0));
  const __m512i flip = _mm512_broadcast_i32x4(_mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0));
  __m512i lo = _mm512_and_si512(v, low4);
  __m512i hi = _mm512_and_si512(_mm512_srli_epi16(v, 4), low4);
  v = _mm512_or_si512(_mm512_slli_epi16(_mm512_shuffle_epi8(table, lo), 4), _mm512_shuffle_epi8(table, hi));
  v = _mm512_shuffle_epi8(v, flip);        /* reverse the 16 bytes of each 128-bit lane */
  return _mm512_shuffle_i64x2(v, v, 0x1B); /* reverse the four lanes */
}
#endif

#ifdef REVCOMP_HAVE_NEON
/* Reverse complement of 64 bases in one NEON register. */
static inline uint8x16_t revcomp__128(uint8x16_t v) {
  v = vrbitq_u8(v);                                                   /* reverse the bits of every byte      */
  v = vbslq_u8(vdupq_n_u8(0x55), vshrq_n_u8(v, 1), vshlq_n_u8(v, 1)); /* put the two bits of each base back  */
  v = vmvnq_u8(v);                                                    /* complement                          */
  v = vrev64q_u8(v);                                                  /* reverse the bytes of each half      */
  return vextq_u8(v, v, 8);                                           /* swap the two halves                 */
}
#endif

/*
 * Reverse complement of n packed bases. Writes REVCOMP_PACKED_BYTES(n) bytes to
 * out; unused bits at the top of the last byte are written as zero, and unused
 * bits in the input are ignored. in and out must not overlap.
 *
 * How it works: the output is produced front to back, 32 bases at a time. Each
 * output word is the reverse complement of the 32 input bases at the mirrored
 * place, counted from the end of the input. When n is not a multiple of 4 those
 * bases do not start on a byte boundary, so the word is read with a small shift.
 * Whatever is left, fewer than 32 bases at the front of the input, is handled
 * like a k-mer.
 */
static inline void revcomp_packed(const uint8_t *in, uint8_t *out, size_t n) {
  const unsigned r = 2 * (unsigned)(n & 3); /* bit offset of every word read below */
  size_t left = n;                          /* input bases not yet used, always the first `left` */
#ifdef REVCOMP_HAVE_AVX512
  /* The second load supplies the bits that the shift pulls in from the next word. Only its first 57 bytes
     are needed, and the mask keeps the load from touching memory past the end of the input. */
  const __mmask64 need = 0x01FFFFFFFFFFFFFFull;
  for (; left >= 256; left -= 256, out += 64) {
    const uint8_t *p = in + (left - 256) / 4;
    __m512i v = _mm512_loadu_si512((const void *)p);
    if (r) {
      __m512i next = _mm512_maskz_loadu_epi8(need, (const void *)(p + 8));
      v = _mm512_or_si512(_mm512_srli_epi64(v, r), _mm512_slli_epi64(next, 64 - r));
    }
    _mm512_storeu_si512((void *)out, revcomp__512(v));
  }
#endif
#ifdef REVCOMP_HAVE_NEON
  const int64x2_t down = vdupq_n_s64(-(int64_t)r), up = vdupq_n_s64(64 - (int64_t)r);
  for (; left >= 64; left -= 64, out += 16) {
    const uint8_t *p = in + (left - 64) / 4;
    uint8x16_t v = vld1q_u8(p);
    if (r) {
      /* The shift pulls bits in from the next word. On the first step only one byte of it exists,
         so it is copied out rather than read past the end of the input. */
      uint8x16_t next;
      if (left == n) {
        uint8_t edge[16] = {0};
        memcpy(edge, p + 8, 9);
        next = vld1q_u8(edge);
      } else {
        next = vld1q_u8(p + 8);
      }
      v = vreinterpretq_u8_u64(vorrq_u64(vshlq_u64(vreinterpretq_u64_u8(v), down), vshlq_u64(vreinterpretq_u64_u8(next), up)));
    }
    vst1q_u8(out, revcomp__128(v));
  }
#endif
  for (; left >= 32; left -= 32, out += 8) {
    const uint8_t *p = in + (left - 32) / 4;
    uint64_t x = revcomp__load64(p);
    if (r) x = (x >> r) | ((uint64_t)p[8] << (64 - r));
    revcomp__store64(out, revcomp64(x));
  }
  if (left) {
    const size_t bytes = (left + 3) / 4;
    uint64_t x = 0;
    for (size_t i = 0; i < bytes; i++) x |= (uint64_t)in[i] << (8 * i);
    x = revcomp64(x) >> (64 - 2 * left);
    for (size_t i = 0; i < bytes; i++) out[i] = (uint8_t)(x >> (8 * i));
  }
}

/* ── Text to packed and back ──────────────────────────────────────────────── */

/* 0 to 3 for A, C, G, T (U counts as T, either case); 4 for anything else. */
static const uint8_t revcomp__code[256] = {
  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
  4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
  4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4
};

/*
 * Pack n characters into REVCOMP_PACKED_BYTES(n) bytes. Returns how many
 * characters were not A, C, G, T or U (in either case). Those positions are
 * stored as A, because two bits have no room for N: if the return value is not
 * zero and the positions matter, keep track of them separately, or use
 * revcomp_ascii, which handles every letter.
 */
static inline size_t revcomp_pack(const char *seq, size_t n, uint8_t *packed) {
  size_t unknown = 0, i = 0, o = 0;
  for (; i + 4 <= n; i += 4, o++) {
    const uint8_t a = revcomp__code[(uint8_t)seq[i]], b = revcomp__code[(uint8_t)seq[i + 1]];
    const uint8_t c = revcomp__code[(uint8_t)seq[i + 2]], d = revcomp__code[(uint8_t)seq[i + 3]];
    unknown += (size_t)((a | b | c | d) >> 2 ? (a >> 2) + (b >> 2) + (c >> 2) + (d >> 2) : 0);
    packed[o] = (uint8_t)((a & 3) | (b & 3) << 2 | (c & 3) << 4 | (d & 3) << 6);
  }
  if (i < n) {
    unsigned byte = 0;
    for (unsigned k = 0; i < n; i++, k += 2) {
      const uint8_t a = revcomp__code[(uint8_t)seq[i]];
      unknown += a >> 2;
      byte |= (unsigned)(a & 3) << k;
    }
    packed[o] = (uint8_t)byte;
  }
  return unknown;
}

/* Unpack n bases into n upper-case characters. No terminating NUL is written. */
static inline void revcomp_unpack(const uint8_t *packed, size_t n, char *seq) {
  for (size_t i = 0; i < n; i++) seq[i] = "ACGT"[(packed[i / 4] >> (2 * (i % 4))) & 3];
}

/* ── Text ─────────────────────────────────────────────────────────────────── */

/* The partner of every character: A-T, C-G, U to A, and the IUPAC codes (R-Y, K-M, B-V, D-H; S, W, N stay).
   Case is kept. Any other byte maps to itself. */
static const uint8_t revcomp__partner[256] = {
    0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15,
   16,  17,  18,  19,  20,  21,  22,  23,  24,  25,  26,  27,  28,  29,  30,  31,
   32,  33,  34,  35,  36,  37,  38,  39,  40,  41,  42,  43,  44,  45,  46,  47,
   48,  49,  50,  51,  52,  53,  54,  55,  56,  57,  58,  59,  60,  61,  62,  63,
   64,  84,  86,  71,  72,  69,  70,  67,  68,  73,  74,  77,  76,  75,  78,  79,
   80,  81,  89,  83,  65,  65,  66,  87,  88,  82,  90,  91,  92,  93,  94,  95,
   96, 116, 118, 103, 104, 101, 102,  99, 100, 105, 106, 109, 108, 107, 110, 111,
  112, 113, 121, 115,  97,  97,  98, 119, 120, 114, 122, 123, 124, 125, 126, 127,
  128, 129, 130, 131, 132, 133, 134, 135, 136, 137, 138, 139, 140, 141, 142, 143,
  144, 145, 146, 147, 148, 149, 150, 151, 152, 153, 154, 155, 156, 157, 158, 159,
  160, 161, 162, 163, 164, 165, 166, 167, 168, 169, 170, 171, 172, 173, 174, 175,
  176, 177, 178, 179, 180, 181, 182, 183, 184, 185, 186, 187, 188, 189, 190, 191,
  192, 193, 194, 195, 196, 197, 198, 199, 200, 201, 202, 203, 204, 205, 206, 207,
  208, 209, 210, 211, 212, 213, 214, 215, 216, 217, 218, 219, 220, 221, 222, 223,
  224, 225, 226, 227, 228, 229, 230, 231, 232, 233, 234, 235, 236, 237, 238, 239,
  240, 241, 242, 243, 244, 245, 246, 247, 248, 249, 250, 251, 252, 253, 254, 255
};

/*
 * Reverse complement of n characters of text. Handles every IUPAC letter and
 * keeps case, so reads with N are safe. out may be the same pointer as in, to
 * work in place; otherwise the two must not overlap. No NUL is written.
 *
 * This works one character at a time. For bulk work on plain ACGT, pack the
 * sequence once and use revcomp_packed.
 */
static inline void revcomp_ascii(const char *in, char *out, size_t n) {
  if (in == out) {
    size_t i = 0, j = n;
    while (i + 1 < j) {
      j--;
      const char a = (char)revcomp__partner[(uint8_t)out[i]];
      out[i] = (char)revcomp__partner[(uint8_t)out[j]];
      out[j] = a;
      i++;
    }
    if (i < j) out[i] = (char)revcomp__partner[(uint8_t)out[i]];
    return;
  }
  for (size_t i = 0; i < n; i++) out[i] = (char)revcomp__partner[(uint8_t)in[n - 1 - i]];
}

#endif /* REVCOMP_H */

/*
 * MIT License
 *
 * Copyright (c) 2026 ptdtan
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */
