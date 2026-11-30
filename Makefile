CXX = gcc
# -O5 doesn’t exist (highest is -O3); also fix missing dash before -mavx2 -mavx512f -mavx512dq 
CXXFLAGS = -O3 -march=native -mtune=native -mavx2 -funroll-loops -DNDEBUG
LDFLAGS = -fopenmp

all: baseline/sw_baseline optimized/sw_opt

baseline/sw_baseline: baseline/sw_baseline.c
	$(CXX) -O2 -o $@ $< $(LDFLAGS)

optimized/sw_opt: optimized/sw_opt.c
	mkdir -p optimized
	$(CXX) $(CXXFLAGS) -o $@ $< $(LDFLAGS)

clean:
	rm -f optimized/sw_opt baseline/sw_baseline
