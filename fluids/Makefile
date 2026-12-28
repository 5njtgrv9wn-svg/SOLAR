# make: the command-line tool; make check: data, C++ against Python, and the GPU lookup
CXXFLAGS := -std=c++20 -O2 -Wall -Wextra
HEAD := fluid.hpp fluid_table.h json.h
METAL_FLUIDS ?= $(basename $(notdir $(wildcard data/fluids/*.json)))
.PHONY: all check check-cpu clean
all: bin/fluid
bin/fluid: tools/fluid.cpp $(HEAD)
	@mkdir -p bin
	clang++ $(CXXFLAGS) -o $@ "$(abspath $<)"
bin/dump: tests/dump.cpp $(HEAD)
	@mkdir -p bin
	clang++ $(CXXFLAGS) -o $@ "$(abspath $<)"
bin/test_metal: tests/test_metal.mm $(HEAD)
	@mkdir -p bin
	clang++ $(CXXFLAGS) -fobjc-arc -o $@ "$(abspath $<)" -framework Foundation -framework Metal
check-cpu: bin/dump bin/fluid
	python3 check.py > bin/check.log || { grep -A9 FAIL bin/check.log; exit 1; }
	@tail -1 bin/check.log
	python3 tests/test_records.py
	python3 tests/test_catalog.py
	python3 tests/made_up.py bin/made_up
	SOLAR_FLUIDS=bin/made_up python3 tests/test_same.py bin/dump
	python3 tests/test_same.py bin/dump
check: check-cpu bin/test_metal
	SOLAR_FLUIDS=bin/made_up bin/test_metal fluid_table.h f0 f8 f10 f13
	bin/test_metal fluid_table.h $(METAL_FLUIDS)
clean:
	rm -rf bin
