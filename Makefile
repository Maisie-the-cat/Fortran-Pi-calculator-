# SPDX-License-Identifier: GPL-3.0-only
FC       = gfortran
FFLAGS  ?= -O2 -Wall -Wextra
OMPFLAGS = -fopenmp
LDLIBS   = -lgmp

all: pi_parallel

pi_parallel: pi_parallel.f90
	$(FC) $(FFLAGS) $(OMPFLAGS) -o $@ $< $(LDLIBS)

test: pi_parallel
	./tests/run_tests.sh

clean:
	rm -f pi_parallel *.o *.mod

.PHONY: all test clean
