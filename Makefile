CXX ?= c++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wextra -Wpedantic -fno-math-errno -fopenmp-simd
LDLIBS ?= $(shell pkg-config --libs fftw3 2>/dev/null || echo -l:libfftw3.so.3)
export MPLCONFIGDIR ?= $(CURDIR)/build/mpl
export XDG_CACHE_HOME ?= $(CURDIR)/build/cache
.PHONY: all test
all: build/hall2d

build/%: src/%.cpp src/model.hpp src/poisson.hpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDLIBS)

build/test_model: tests/test_model.cpp src/model.hpp src/poisson.hpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) -Isrc $< -o $@ $(LDLIBS)

test: build/hall2d build/work build/test_model
	./build/test_model
	python -m unittest -v test_analyze tests/test_cli.py

.PHONY: study
# With a full set of raw CSVs, regenerate all derived files.
ROOT ?= results
study: build/work
	python analyze.py "$(ROOT)"
	python verify.py "$(ROOT)"
	python report.py "$(ROOT)"
	python explore.py "$(ROOT)"
