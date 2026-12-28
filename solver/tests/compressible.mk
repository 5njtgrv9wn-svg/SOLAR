# Include after tests/flow.mk. Only the Metal runtime is shared with low speed.
COMPRESSIBLE_OBJECTS := build/shock.o
COMPRESSIBLE_LIBS := $(FLOW_LIBS)
build/shock_metal.inc: base/kernel.h compressible/hllc.h tests/compressible.mk
	@mkdir -p build
	@{ echo 'R"SHOCK_KERNEL('; sed '/^[ ]*#[ ]*include[ ]*"/d' $(filter %.h,$^); echo ')SHOCK_KERNEL"'; } > $@
build/shock.o: compressible/shock.cpp build/shock_metal.inc
	$(CXX) $(FLOW_CXXFLAGS) -c $< -o $@
build/compressible_test.o: tests/compressible.cpp
	@mkdir -p build
	$(CXX) $(FLOW_CXXFLAGS) -c $< -o $@
bin/compressible-test: build/compressible_test.o $(COMPRESSIBLE_OBJECTS) $(filter build/flow_metal.o,$(FLOW_OBJECTS))
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) $^ -o $@ $(COMPRESSIBLE_LIBS)
.PHONY: compressible-test compressible-metal-test
compressible-test: bin/compressible-test
	./bin/compressible-test
	./bin/compressible-test float
compressible-metal-test: bin/compressible-test
	./bin/compressible-test gpu
-include build/compressible_test.d build/shock.d
