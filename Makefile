# Builds every solver used by the experiment runner (src/benchmark/run_experiments.py).
#   make            -> src/ens/ens, src/ils/ils, src/third_party/lkh/LKH, src/lkh_cbm/lkh_standalone, src/mrns/mrns
# Linkern is not built here: it is an external Concorde binary passed via --linkern-path / LINKERN_PATH.

CC ?= gcc
CXX ?= g++

all: ens ils lkh lkh_standalone mrns

ens: src/ens/ens
src/ens/ens: src/ens/ens.c src/lkh_common/seed.h src/lkh_common/spawn.h src/lkh_common/lkh_params.h
	$(CC) -O2 -std=c11 -Wall -o $@ $< -lm

ils: src/ils/ils
src/ils/ils: src/ils/ils.cpp src/lkh_common/seed.h src/lkh_common/spawn.h src/lkh_common/lkh_params.h
	$(CXX) -O2 -std=c++17 -Wall -Wextra -o $@ $<

lkh:
	$(MAKE) -C src/third_party/lkh

lkh_standalone: src/lkh_cbm/lkh_standalone
src/lkh_cbm/lkh_standalone: src/lkh_cbm/lkh_standalone.cpp src/lkh_common/column_store.hpp src/lkh_common/lkh_params.h src/lkh_common/spawn.h src/third_party/json/json.hpp
	$(CXX) -fopenmp -std=c++17 -O3 -march=native -o $@ $<

mrns:
	$(MAKE) -C src/mrns mrns

clean:
	rm -f src/ens/ens src/ils/ils src/lkh_cbm/lkh_standalone
	$(MAKE) -C src/mrns clean

.PHONY: all ens ils lkh lkh_standalone mrns clean
