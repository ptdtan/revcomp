# revcomp

Fast reverse complement of DNA in one C header.

With two bits per base (A = 00, C = 01, G = 10, T = 11), every base is the
bitwise opposite of its partner. The reverse complement of a packed sequence is
then a bit reversal and a NOT, a whole word or register at a time.

## Use it

Copy [`revcomp.h`](revcomp.h) into your project and include it. There is nothing
to build or link. It is C99 and also compiles as C++.

```c
#include "revcomp.h"
#include <stdio.h>
#include <string.h>

int main(void) {
  const char *seq = "GATTACA";
  size_t n = strlen(seq);
  char out[8] = {0};

  /* text in, text out */
  revcomp_ascii(seq, out, n);
  puts(out); /* TGTAATC */

  /* packed: convert once, then stay packed */
  uint8_t packed[REVCOMP_PACKED_BYTES(7)], rc[REVCOMP_PACKED_BYTES(7)];
  revcomp_pack(seq, n, packed);
  revcomp_packed(packed, rc, n);
  revcomp_unpack(rc, n, out);
  puts(out); /* TGTAATC */
  return 0;
}
```

| Function | What it does |
|---|---|
| `revcomp_ascii(in, out, n)` | Text. Handles every IUPAC letter, `N` included, and keeps case. Works in place when `in == out`. |
| `revcomp_packed(in, out, n)` | Packed bases, any length. The fast path. `in` and `out` must not overlap. |
| `revcomp_kmer(x, k)` | One k-mer of 1 to 32 bases, in the low `2k` bits of a `uint64_t`. |
| `revcomp_pack(seq, n, packed)` | Text to packed. Returns how many letters were not A, C, G, T or U. |
| `revcomp_unpack(packed, n, seq)` | Packed to text. |

`n` is always a number of bases. No function allocates memory or writes a
terminating NUL.

## Packed format

Base `i` is in byte `i / 4`, at bits `2 * (i % 4)`, so the first base is the
lowest two bits of the first byte. `n` bases take `REVCOMP_PACKED_BYTES(n)`
bytes. On a little-endian machine this is the same layout as an array of
`uint64_t` with 32 bases to a word.

## Good to know

- **Two bits have no room for `N`.** `revcomp_pack` stores unknown letters as A
  and tells you how many there were. Keep their positions yourself, or use
  `revcomp_ascii`.
- **`revcomp_ascii` works one letter at a time.** The speed is in
  `revcomp_packed`, so pack once and stay packed.
- **The instruction set is chosen when you compile.** On x86, `-march=native` or
  `-mavx512bw` enables the AVX-512 path, 256 bases per step. The binary then
  needs a CPU that has it. Other x86 builds use 64-bit words, which is much
  slower.
- **arm64 needs no flags.** It uses `RBIT` and NEON, 64 bases per step. This path
  passes its tests on an Apple M4 and under QEMU.
- Define `REVCOMP_NO_SIMD` before including the header to force the plain code.

## Tests

```bash
make test
```

This checks every length from 0 to 3,000 bases against a base-by-base reference,
on the fastest path your CPU has, on the plain 64-bit path, and as C++. It is the
only command you need, on Linux or on a Mac.

| Command | Extra check | Needs |
|---|---|---|
| `make test-sanitize` | Address and undefined-behaviour sanitizers | gcc or clang |
| `make test-ntl` | Independent check using linear algebra over GF(2) | [NTL](https://libntl.org/) and GMP (`apt install libntl-dev libgmp-dev`, or `brew install ntl`) |
| `make test-arm64` | The arm64 path | Nothing on an arm64 machine. On x86 Linux, `apt install gcc-aarch64-linux-gnu qemu-user`. Not available on Intel Macs. |

## Benchmark

```bash
git clone https://github.com/ptdtan/revcomp.git
cd revcomp
make bench
```

This times each method on one core, in and out of cache, in a few seconds. Close
other programs first, and run it two or three times: the numbers should agree.

To compare compilers, name one and rebuild:

```bash
make clean bench CC=clang
```

One run on an Apple M4, with Apple clang 17, in billions of bases per
second:

| Method | 2^20 bases, in cache | 2^28 bases, out of cache |
|---|---:|---:|
| Text, `revcomp_ascii` | 5.31 | |
| Packed, one base at a time | 0.57 | |
| Packed, `revcomp64` loop, not vectorised | 100.4 | 87.6 |
| Packed, `revcomp64` loop, compiler's best | 146.9 | 141.7 |
| Packed, `revcomp_packed` | 147.2 | 142.7 |
| Packed, `revcomp_packed`, 2^20 - 1 bases | 101.3 | |

## Credits

The bit reversal is Donald Knuth's, from *The Art of Computer Programming*,
Volume 4A, section 7.1.3, with the first round left out so that the two bits of
each base stay in order. Thang Tran showed me the trick.

## License

[MIT](LICENSE)
