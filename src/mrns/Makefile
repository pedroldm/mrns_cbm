CXX = g++
CXXFLAGS = -Wall -Wextra -std=c++17 -O3 -march=native

HEADERS = mrns.hpp ../lkh_common/column_store.hpp ../lkh_common/lkh_params.h ../lkh_common/seed.h ../lkh_common/spawn.h ../third_party/json/json.hpp

mrns: main.cpp mrns.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -o mrns main.cpp mrns.cpp

tests/test_mrns: tests/test_mrns.cpp mrns.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -o tests/test_mrns tests/test_mrns.cpp mrns.cpp

# C++ unit tests (some need ../LKH/LKH, or $LKH_PATH, and are skipped without it),
# then the command-line tests (they need ./mrns and LKH).
test: mrns tests/test_mrns
	./tests/test_mrns
	python3 -m unittest discover -s tests -p 'test_cli.py'

clean:
	rm -f mrns tests/test_mrns

.PHONY: test clean
