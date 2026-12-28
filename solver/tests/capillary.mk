# Include after tests/flow.mk. Limits and theory in docs/research/08-capillary.md.
build/capillary_test.o: tests/capillary.cpp
	@mkdir -p build
	$(CXX) $(FLOW_CXXFLAGS) -c $< -o $@
bin/capillary-test: build/capillary_test.o $(FLOW_OBJECTS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $^ $(FLOW_LIBS)
.PHONY: capillary-test capillary-metal-test
capillary-test: bin/capillary-test
	./bin/capillary-test
capillary-metal-test: bin/capillary-test
	./bin/capillary-test --metal
-include build/capillary_test.d
