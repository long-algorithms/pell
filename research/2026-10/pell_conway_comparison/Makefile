CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
LDLIBS ?= -lgmpxx -lgmp

.PHONY: all test bench clean
all: full_fast cf_fast

full_fast: conway_full_fast.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDLIBS)

cf_fast: continued_fraction_fast.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDLIBS)

test: all
	python3 verify_faster.py

bench: all
	python3 benchmark_full_output.py 28

clean:
	rm -f full_fast cf_fast
