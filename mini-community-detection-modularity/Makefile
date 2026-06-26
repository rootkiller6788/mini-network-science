CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
EXE = .exe
LIB = build/libcommunity_modularity.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_community.c
TEST_BIN = build/test_community$(EXE)
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%$(EXE),$(EXAMPLE_SRCS))

.PHONY: all builddir clean test examples demo

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -lcommunity_modularity $(LDFLAGS)
	$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/%$(EXE): examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lcommunity_modularity $(LDFLAGS)

demo: examples
	@echo "=== Running Karate Club Demo ==="
	build/karate_club$(EXE)
	@echo ""
	@echo "=== Running LFR Benchmark Demo ==="
	build/lfr_benchmark$(EXE)
	@echo ""
	@echo "=== Running Dolphin Network Demo ==="
	build/dolphin_network$(EXE)

clean:
	rm -rf build
