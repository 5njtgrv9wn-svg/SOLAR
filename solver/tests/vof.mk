# Include after tests/flow.mk. Test the exact kernel objects used by the solver.
build/vof_test.o: tests/vof.cpp
	@mkdir -p build
	$(CXX) $(FLOW_CXXFLAGS) -c $< -o $@
bin/vof-test: build/vof_test.o $(FLOW_OBJECTS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $^ $(FLOW_LIBS)
.PHONY: vof-test vof-metal-test
vof-test: bin/vof-test
	./bin/vof-test
vof-metal-test: bin/vof-test
	./bin/vof-test --metal
-include build/vof_test.d
