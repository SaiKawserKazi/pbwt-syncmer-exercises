# One-command build and test:
#   make          build bin/pbwt, bin/syncmer_graph and both test programs
#   make test     build and run all tests
#   make clean
CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -pedantic
BIN      := bin
EXE      :=
ifeq ($(OS),Windows_NT)
  EXE := .exe
  # static runtime: the .exe files run without MinGW DLLs on PATH
  CXXFLAGS += -static
endif

PBWT_LIB := pbwt/pbwt.cpp
SYNC_LIB := syncmer/syncmer.cpp

all: $(BIN)/pbwt$(EXE) $(BIN)/test_pbwt$(EXE) $(BIN)/syncmer_graph$(EXE) $(BIN)/test_syncmer$(EXE)

$(BIN):
	mkdir -p $(BIN)

$(BIN)/pbwt$(EXE): pbwt/main.cpp $(PBWT_LIB) pbwt/pbwt.hpp | $(BIN)
	$(CXX) $(CXXFLAGS) -o $@ pbwt/main.cpp $(PBWT_LIB)

$(BIN)/test_pbwt$(EXE): pbwt/test_pbwt.cpp $(PBWT_LIB) pbwt/pbwt.hpp pbwt/brute.hpp | $(BIN)
	$(CXX) $(CXXFLAGS) -o $@ pbwt/test_pbwt.cpp $(PBWT_LIB)

$(BIN)/syncmer_graph$(EXE): syncmer/main.cpp $(SYNC_LIB) syncmer/syncmer.hpp | $(BIN)
	$(CXX) $(CXXFLAGS) -o $@ syncmer/main.cpp $(SYNC_LIB)

$(BIN)/test_syncmer$(EXE): syncmer/test_syncmer.cpp $(SYNC_LIB) syncmer/syncmer.hpp | $(BIN)
	$(CXX) $(CXXFLAGS) -o $@ syncmer/test_syncmer.cpp $(SYNC_LIB)

test: all
	./$(BIN)/test_pbwt$(EXE)
	./$(BIN)/test_syncmer$(EXE)

clean:
	rm -rf $(BIN)

.PHONY: all test clean
