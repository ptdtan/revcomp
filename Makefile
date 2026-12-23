# revcomp.h is a single header: there is nothing to build or install.
# This Makefile only compiles and runs the tests.

CC      ?= cc
CXX     ?= c++
CFLAGS  ?= -O2 -Wall -Wextra
CXXFLAGS ?= -O2 -Wall -Wextra

# Use everything this machine's CPU has. arm64 needs no flags.
ifneq (,$(filter arm64 aarch64,$(shell uname -m)))
NATIVE ?=
else
NATIVE ?= -march=native
endif

ARM_CC  ?= aarch64-linux-gnu-gcc
ARM_RUN ?= qemu-aarch64 -L /usr/aarch64-linux-gnu

B    := build
TEST := tests/revcomp_test.c

.PHONY: all test test-sanitize test-ntl test-arm64 clean

all: test

# The fastest path on this CPU, the plain 64-bit path, and the header as C++.
test: $(B)/native $(B)/plain $(B)/cxx
	./$(B)/native
	./$(B)/plain
	./$(B)/cxx

# The same tests under the address and undefined-behaviour sanitizers.
test-sanitize: $(B)/native-san $(B)/plain-san
	./$(B)/native-san
	./$(B)/plain-san

# Cross-check against linear algebra over GF(2). Needs NTL and GMP.
test-ntl: $(B)/ntl
	./$(B)/ntl

# The arm64 path from another machine. Needs a cross-compiler and QEMU.
test-arm64: $(B)/arm64
	$(ARM_RUN) ./$(B)/arm64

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

$(B)/ntl: tests/revcomp_ntl.cpp revcomp.h | $(B)
	$(CXX) $(CXXFLAGS) $(NATIVE) -I. -o $@ $< $(LDFLAGS) -lntl -lgmp -pthread

$(B)/arm64: $(TEST) revcomp.h | $(B)
	$(ARM_CC) $(CFLAGS) -I. -o $@ $<

$(B):
	mkdir -p $@

clean:
	rm -rf $(B)
