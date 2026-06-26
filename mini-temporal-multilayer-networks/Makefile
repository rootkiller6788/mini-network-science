# Makefile — mini-temporal-multilayer-networks
#
# Builds: library, tests, examples, demos, benches
# Target: make test  → compile and run all tests

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c11 -Iinclude
LDFLAGS  = -lm
LEANC    = lean

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EXA_DIR  = examples
BCH_DIR  = benches
DMO_DIR  = demos

# Source files
SRCS = $(SRC_DIR)/temporal_multilayer.c \
       $(SRC_DIR)/temporal_path.c \
       $(SRC_DIR)/multilayer_centrality.c \
       $(SRC_DIR)/multilayer_community.c \
       $(SRC_DIR)/multilayer_diffusion.c \
       $(SRC_DIR)/supra_adjacency.c

OBJS = $(SRCS:.c=.o)

# Main targets
.PHONY: all clean test run-test run-examples run-bench run-demo

all: test

# Compile library objects
%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# Test executable
$(TST_DIR)/test_temporal_multilayer: $(OBJS) $(TST_DIR)/test_temporal_multilayer.c
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(TST_DIR)/test_temporal_multilayer.c $(LDFLAGS)

# Example executables
$(EXA_DIR)/example_transportation: $(OBJS) $(EXA_DIR)/example_transportation_network.c
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(EXA_DIR)/example_transportation_network.c $(LDFLAGS)

$(EXA_DIR)/example_epidemic: $(OBJS) $(EXA_DIR)/example_epidemic_spreading.c
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(EXA_DIR)/example_epidemic_spreading.c $(LDFLAGS)

$(EXA_DIR)/example_brain: $(OBJS) $(EXA_DIR)/example_brain_connectome.c
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(EXA_DIR)/example_brain_connectome.c $(LDFLAGS)

# Benchmark executable
$(BCH_DIR)/bench_temporal_multilayer: $(OBJS) $(BCH_DIR)/bench_temporal_multilayer.c
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(BCH_DIR)/bench_temporal_multilayer.c $(LDFLAGS)

# Demo executable
$(DMO_DIR)/demo_temporal_multilayer: $(OBJS) $(DMO_DIR)/demo_temporal_multilayer.c
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(DMO_DIR)/demo_temporal_multilayer.c $(LDFLAGS)

# Build and run tests
test: $(TST_DIR)/test_temporal_multilayer
	@echo "=== Running Tests ==="
	./$(TST_DIR)/test_temporal_multilayer
	@echo "=== Tests Complete ==="

# Build objects only
build: $(OBJS)
	@echo "Library built successfully."

# Build all examples
examples: $(EXA_DIR)/example_transportation \
          $(EXA_DIR)/example_epidemic \
          $(EXA_DIR)/example_brain
	@echo "All examples built."

# Run all examples
run-examples: examples
	@echo "=== Example: Transportation Network ==="
	./$(EXA_DIR)/example_transportation
	@echo ""
	@echo "=== Example: Epidemic Spreading ==="
	./$(EXA_DIR)/example_epidemic
	@echo ""
	@echo "=== Example: Brain Connectome ==="
	./$(EXA_DIR)/example_brain

# Benchmarks
bench: $(BCH_DIR)/bench_temporal_multilayer
	./$(BCH_DIR)/bench_temporal_multilayer

# Demo
demo: $(DMO_DIR)/demo_temporal_multilayer
	./$(DMO_DIR)/demo_temporal_multilayer

# Clean
clean:
	rm -f $(OBJS)
	rm -f $(TST_DIR)/test_temporal_multilayer
	rm -f $(EXA_DIR)/example_transportation
	rm -f $(EXA_DIR)/example_epidemic
	rm -f $(EXA_DIR)/example_brain
	rm -f $(BCH_DIR)/bench_temporal_multilayer
	rm -f $(DMO_DIR)/demo_temporal_multilayer
	@echo "Clean complete."

# Count lines (for auditing)
count:
	@echo "include/ lines:"
	@wc -l $(INC_DIR)/*.h
	@echo "src/ lines:"
	@wc -l $(SRC_DIR)/*.c $(SRC_DIR)/*.lean 2>/dev/null || wc -l $(SRC_DIR)/*.c
	@echo "---"
	@echo "Total include/ + src/ lines:"
	@cat $(INC_DIR)/*.h $(SRC_DIR)/*.c $(SRC_DIR)/*.lean 2>/dev/null | wc -l

# Safety checks (per SKILL.md §10)
safety:
	@echo "=== Filler Detection ==="
	@grep -rn "_fn[0-9]" $(SRC_DIR)/ $(INC_DIR)/ || echo "  _fn[0-9]: CLEAN"
	@grep -rn "_aux[0-9]" $(SRC_DIR)/ $(INC_DIR)/ || echo "  _aux[0-9]: CLEAN"
	@grep -rn "_ext[0-9][^a-z]" $(SRC_DIR)/ $(INC_DIR)/ || echo "  _ext[0-9]: CLEAN"
	@grep -rn "algorithm variant" $(SRC_DIR)/ || echo "  algorithm variant: CLEAN"
	@grep -rn "auxiliary function" $(SRC_DIR)/ || echo "  auxiliary function: CLEAN"
	@grep -rn "extension point" $(SRC_DIR)/ || echo "  extension point: CLEAN"
	@grep -rn "supplemental assert" $(SRC_DIR)/ || echo "  supplemental assert: CLEAN"
	@echo "=== Lean Filler Detection ==="
	@grep -rn "SystemMetric" $(SRC_DIR)/*.lean 2>/dev/null || echo "  SystemMetric: CLEAN"
	@grep -rn "traceability_matrix" $(SRC_DIR)/*.lean 2>/dev/null || echo "  traceability_matrix: CLEAN"
	@grep -rn "by trivial" $(SRC_DIR)/*.lean 2>/dev/null || echo "  by trivial: CHECK_MANUALLY"
	@grep -rn "\bsorry\b" $(SRC_DIR)/*.lean 2>/dev/null || echo "  sorry: CLEAN"
	@echo "=== Stub Detection ==="
	@echo "  (manual check recommended for files < 200 bytes)"
	@find . -name "*.c" -size -200c 2>/dev/null || echo "  No small .c files found"
	@echo "=== Safety Review Complete ==="
