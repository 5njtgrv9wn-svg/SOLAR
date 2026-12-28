# Every src/<name>.cpp becomes bin/<name>. Needs only a C++20 compiler.
CXX = clang++
CXXFLAGS = -std=c++20 -O2 -Wall -Wextra
BINS = $(patsubst src/%.cpp,bin/%,$(wildcard src/*.cpp))
all: $(BINS)
bin/%: src/%.cpp $(wildcard src/*.hpp)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<
test: all
	python3 tests/test_box.py
.PHONY: all test
