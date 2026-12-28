CXX = clang++
CXXFLAGS = -O3 -std=c++20 -Wall -Wextra -ffp-contract=on
DRIVER := $(patsubst driver/%.cpp,build/%.o,$(wildcard driver/*.cpp))

.PHONY: all check check-metal initial-test clean
all: bin/solar
include tests/flow.mk
include tests/vof.mk
include tests/capillary.mk
include tests/compressible.mk

build/%.o: driver/%.cpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@
bin/solar: $(DRIVER) $(FLOW_OBJECTS) $(COMPRESSIBLE_OBJECTS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) $^ -o $@ $(FLOW_LIBS)
bin/initial-test: tests/initial.cpp build/initial.o
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) $^ -o $@
initial-test: bin/initial-test
	./bin/initial-test
check: all initial-test flow-test vof-test capillary-test compressible-test
check-metal: all flow-metal-test vof-metal-test capillary-metal-test compressible-metal-test
clean:
	rm -rf bin build
-include $(DRIVER:.o=.d)
