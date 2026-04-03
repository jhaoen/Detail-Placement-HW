CXX =/opt/homebrew/bin/g++-15
CXXFLAGS = -std=c++17 -O3 -Wall -g -fopenmp

BINDIR = ../bin
SRC = hw3.cpp
TARGET = $(BINDIR)/hw3

.DEFAULT_GOAL := rebuild
rebuild: clean all

all: $(TARGET)

$(TARGET): $(SRC)
	@mkdir -p $(BINDIR)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(SRC)

run: all
	@timeout 300 $(TARGET) $(ARGS)

# Run specific test cases
test1: all
	@timeout 300 $(TARGET) ../testcase/public1.lef ../testcase/public1.def ../output/public1.def

test2: all
	@timeout 300 $(TARGET) ../testcase/public2.lef ../testcase/public2.def ../output/public2.def

test3: all
	@timeout 300 $(TARGET) ../testcase/public3.lef ../testcase/public3.def ../output/public3.def

test4: all
	@timeout 300 $(TARGET) ../testcase/public4.lef ../testcase/public4.def ../output/public4.def

# Run all tests
test: all
	@echo "Running public1..."
	@timeout 300 $(TARGET) ../testcase/public1.lef ../testcase/public1.def ../output/public1.def
	@echo "Running public2..."
	@timeout 300 $(TARGET) ../testcase/public2.lef ../testcase/public2.def ../output/public2.def
	@echo "Running public3..."
	@timeout 300 $(TARGET) ../testcase/public3.lef ../testcase/public3.def ../output/public3.def
	@echo "Running public4..."
	@timeout 300 $(TARGET) ../testcase/public4.lef ../testcase/public4.def ../output/public4.def
	@echo "All tests completed!"

clean:
	@rm -rf $(BINDIR)

.PHONY: all run test test1 test2 test3 test4 clean rebuild
