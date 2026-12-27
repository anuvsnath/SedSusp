CXX      ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -fopenmp

settle: main.cpp include/*.hpp
	$(CXX) $(CXXFLAGS) -Iinclude main.cpp -o $@

mpi: main.cpp include/*.hpp
	mpicxx $(CXXFLAGS) -DUSE_MPI -DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX -Iinclude main.cpp -o settle_mpi

clean:
	rm -f settle settle_mpi
.PHONY: mpi clean
