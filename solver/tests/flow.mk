# Include from solver/Makefile. Generated Metal source makes the binary relocatable.
FLOW_OBJECTS := build/stepper.o build/flow_kernels.o
FLOW_LIBS :=
ifeq ($(shell uname -s),Darwin)
FLOW_OBJECTS += build/flow_metal.o
FLOW_LIBS += -framework Foundation -framework Metal
endif
FLOW_CXXFLAGS = $(CXXFLAGS) -std=c++20 -MMD -MP -Ibuild
build/flow_metal.o: base/metal.mm base/metal.h
	@mkdir -p build
	$(CXX) $(FLOW_CXXFLAGS) -fobjc-arc -c $< -o $@
build/flow_metal.inc: base/kernel.h base/linear.h lowspeed/flow.h lowspeed/vof.h lowspeed/properties.h tests/flow.mk
	@mkdir -p build
	@{ echo 'R"SOLAR_KERNEL('; sed '/^[ ]*#[ ]*include[ ]*"/d' $(filter %.h,$^); echo ')SOLAR_KERNEL"'; } > $@
build/flow_kernels.o: lowspeed/kernels.cpp build/flow_metal.inc
	$(CXX) $(FLOW_CXXFLAGS) -c $< -o $@
build/stepper.o: lowspeed/stepper.cpp
	@mkdir -p build
	$(CXX) $(FLOW_CXXFLAGS) -c $< -o $@
build/flow_test.o: tests/flow.cpp
	@mkdir -p build
	$(CXX) $(FLOW_CXXFLAGS) -c $< -o $@
bin/flow-test: build/flow_test.o $(FLOW_OBJECTS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $^ $(FLOW_LIBS)
.PHONY: flow-test flow-metal-test flow-profiles
flow-test: bin/flow-test
	./bin/flow-test
	./bin/flow-test float
	./bin/flow-test profiles
flow-metal-test: bin/flow-test
	./bin/flow-test gpu
flow-profiles: bin/flow-test
	./bin/flow-test profiles
-include $(FLOW_OBJECTS:.o=.d) build/flow_test.d
