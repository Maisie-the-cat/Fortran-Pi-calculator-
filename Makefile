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

# Optional native build (not portable; do not distribute the binary).
native: pi_parallel.f90
	$(FC) -O3 -march=native -Wall -Wextra $(OMPFLAGS) -o pi_parallel $< $(LDLIBS)

sanitise: pi_parallel.f90
	$(FC) -O1 -g -Wall -Wextra -fsanitize=address,undefined $(OMPFLAGS) -o pi_parallel_san $< $(LDLIBS)
	OMP_NUM_THREADS=4 ./pi_parallel_san 1000 --quiet > /dev/null

clean:
	rm -f pi_parallel pi_parallel_san *.o *.mod

.PHONY: all test clean native sanitise
