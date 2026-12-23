# revcomp.h is a single header: there is nothing to build or install.
# This Makefile only compiles and runs the tests and the benchmark.

CC      ?= cc
CXX     ?= c++
CFLAGS  ?= -O2 -Wall -Wextra
CXXFLAGS ?= -O2 -Wall -Wextra
BENCH_CFLAGS ?= -O3 -Wall -Wextra

# Use everything this machine's CPU has. arm64 needs no flags.
OS   := $(shell uname -s)
ARCH := $(shell uname -m)
ifneq (,$(filter arm64 aarch64,$(ARCH)))
NATIVE ?=
else
NATIVE ?= -march=native
endif

# Homebrew's folder is not on the compiler's search path on Apple silicon.
ifeq ($(OS),Darwin)
BREW := $(shell brew --prefix 2>/dev/null)
ifneq (,$(BREW))
NTL_FLAGS ?= -I$(BREW)/include -L$(BREW)/lib
endif
endif

# Only for testing the arm64 path from an x86 Linux machine.
ARM_CC  ?= aarch64-linux-gnu-gcc
ARM_RUN ?= qemu-aarch64 -L /usr/aarch64-linux-gnu

B    := build
TEST := tests/revcomp_test.c

.PHONY: all test bench test-sanitize test-ntl test-arm64 clean

all: test

# The fastest path on this CPU, the plain 64-bit path, and the header as C++.
test: $(B)/native $(B)/plain $(B)/cxx
	./$(B)/native
	./$(B)/plain
	./$(B)/cxx

# Speed on this machine, on one core. Takes a few seconds.
bench: $(B)/bench
	./$(B)/bench

# The same tests under the address and undefined-behaviour sanitizers.
test-sanitize: $(B)/native-san $(B)/plain-san
	./$(B)/native-san
	./$(B)/plain-san

# Cross-check against linear algebra over GF(2). Needs NTL and GMP.
test-ntl: $(B)/ntl
	./$(B)/ntl

# The arm64 path. On an arm64 machine (Apple silicon included) this runs natively.
# On x86 Linux it needs a cross-compiler and QEMU.
ifneq (,$(filter arm64 aarch64,$(ARCH)))
test-arm64: $(B)/native
	./$(B)/native
else ifeq ($(OS),Darwin)
test-arm64:
	@echo "test-arm64 cannot run on an Intel Mac. Use 'make test' to test this machine."
	@exit 1
else
test-arm64: $(B)/arm64
	$(ARM_RUN) ./$(B)/arm64
endif

$(B)/native: $(TEST) revcomp.h | $(B)
	$(CC) -std=c99 $(CFLAGS) $(NATIVE) -I. -o $@ $<

$(B)/plain: $(TEST) revcomp.h | $(B)
	$(CC) -std=c99 $(CFLAGS) -DREVCOMP_NO_SIMD -I. -o $@ $<

$(B)/cxx: $(TEST) revcomp.h | $(B)
	$(CXX) $(CXXFLAGS) $(NATIVE) -I. -x c++ -o $@ $<

$(B)/native-san: $(TEST) revcomp.h | $(B)
	$(CC) $(CFLAGS) -g $(NATIVE) -fsanitize=address,undefined -fno-sanitize-recover=all -I. -o $@ $<

$(B)/plain-san: $(TEST) revcomp.h | $(B)
	$(CC) $(CFLAGS) -g -DREVCOMP_NO_SIMD -fsanitize=address,undefined -fno-sanitize-recover=all -I. -o $@ $<

$(B)/bench: bench/bench.c revcomp.h | $(B)
	$(CC) -std=c99 $(BENCH_CFLAGS) $(NATIVE) -I. -o $@ $<

$(B)/ntl: tests/revcomp_ntl.cpp revcomp.h | $(B)
	$(CXX) -std=c++11 $(CXXFLAGS) $(NATIVE) -I. $(NTL_FLAGS) -o $@ $< $(LDFLAGS) -lntl -lgmp -pthread

$(B)/arm64: $(TEST) revcomp.h | $(B)
	@command -v $(ARM_CC) >/dev/null || { echo "$(ARM_CC) not found. On Debian or Ubuntu: apt install gcc-aarch64-linux-gnu qemu-user"; exit 1; }
	$(ARM_CC) $(CFLAGS) -I. -o $@ $<

$(B):
	mkdir -p $@

clean:
	rm -rf $(B)
