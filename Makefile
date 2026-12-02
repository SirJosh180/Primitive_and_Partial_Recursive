CXX ?= g++
CXXFLAGS ?= -O2 -std=c++17
all: rtdop gates
rtdop: rtdop.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<
gates: gates.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<
clean:
	rm -f rtdop gates
