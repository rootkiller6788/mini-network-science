CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
LIB = build/libnlc.a
SRCS = src/nlc_graph.c src/nlc_matrix.c src/nlc_matching.c src/nlc_controllability.c src/nlc_structural.c src/nlc_driver.c src/nlc_centrality.c src/nlc_energy.c src/nlc_applications.c
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_nlc.c
TEST_BIN = build/test_nlc
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%,$(EXAMPLE_SRCS))
BENCH_SRC = benches/bench_nlc.c
BENCH_BIN = build/bench_nlc

.PHONY: all clean test examples demo bench

all: builddir $(LIB)

builddir:
	mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -lnlc $(LDFLAGS)
	./$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lnlc $(LDFLAGS)

demo: examples
	@echo "=== Example 1: Driver Node Identification ==="
	./build/example1_driver_nodes
	@echo ""
	@echo "=== Example 2: Control Centrality ==="
	./build/example2_control_centrality
	@echo ""
	@echo "=== Example 3: Real-World Networks ==="
	./build/example3_real_network

bench: all
	$(CC) $(CFLAGS) -o $(BENCH_BIN) $(BENCH_SRC) -Lbuild -lnlc $(LDFLAGS)
	./$(BENCH_BIN)

clean:
	rm -rf build
