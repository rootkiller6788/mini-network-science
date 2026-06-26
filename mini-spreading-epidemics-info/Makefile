CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
LIB = build/libspreading_epidemics.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_epidemics.c
TEST_BIN = build/test_epidemics
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%,$(EXAMPLE_SRCS))

.PHONY: all builddir clean test examples demo

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -lspreading_epidemics $(LDFLAGS)
	./$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lspreading_epidemics $(LDFLAGS)

demo: examples
	@echo "=== Running Example 1: SIR Simulation ==="
	./build/example1_sir_simulation
	@echo ""
	@echo "=== Running Example 2: Network Epidemic ==="
	./build/example2_network_epidemic
	@echo ""
	@echo "=== Running Example 3: Vaccination Strategies ==="
	./build/example3_vaccination

clean:
	rm -rf build
