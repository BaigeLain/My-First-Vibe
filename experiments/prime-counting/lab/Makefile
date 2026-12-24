PC = ../pc
FLAGS := -std=c++20 -O3 -march=native -DNDEBUG -pthread
PS := $(PC)/lib/primesieve
INC := -I$(PC)/include -I$(PC)/src -I$(PS)/include -I$(PS)/src
SRC := $(foreach d, . arch/x86 lmo gourdon deleglise-rivat sieve threadpool nth_prime,$(wildcard $(PC)/src/$(d)/*.cpp))
OBJ := $(patsubst $(PC)/%.cpp,build/%.o,$(SRC) $(wildcard $(PS)/src/*.cpp $(PS)/src/arch/x86/*.cpp))
all: bench choose
libpc.a: $(OBJ)
	ar rcs $@ $^
build/lib/primesieve/%.o: $(PS)/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(FLAGS) -I$(PS)/include -I$(PS)/src -c $< -o $@
build/%.o: $(PC)/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(FLAGS) $(INC) -c $< -o $@
bench: bench.cpp libpc.a
	$(CXX) $(FLAGS) $(INC) $^ -o $@
pc-cli: $(wildcard $(PC)/src/app/*.cpp) libpc.a
	$(CXX) $(FLAGS) $(INC) $^ -o $@
choose: choose.cpp policy.hpp libpc.a
	$(CXX) $(FLAGS) $(INC) choose.cpp libpc.a -o $@
