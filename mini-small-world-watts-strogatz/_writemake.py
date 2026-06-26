
path = r"F:
ano-everything\mini-complex-control-theory. mini-network-science\mini-small-world-watts-strogatz\Makefile"
content = """# Makefile - Watts-Strogatz Small-World Network Library
CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
AR       = ar
ARFLAGS  = rcs
BLD_DIR  = build

.PHONY: all clean test examples demos benches

all: lib test

lib: $(BLD_DIR)/libsmallworld.a

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(BLD_DIR)/graph_core.o: src/graph_core.c | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(BLD_DIR)/ws_model.o: src/ws_model.c | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(BLD_DIR)/small_world.o: src/small_world.c | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(BLD_DIR)/network_metrics.o: src/network_metrics.c | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(BLD_DIR)/libsmallworld.a: $(BLD_DIR)/graph_core.o $(BLD_DIR)/ws_model.o $(BLD_DIR)/small_world.o $(BLD_DIR)/network_metrics.o
	$(AR) $(ARFLAGS) $@ $^

$(BLD_DIR)/test_small_world: tests/test_small_world.c $(BLD_DIR)/libsmallworld.a | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lsmallworld -lm -o $@

test: $(BLD_DIR)/test_small_world
	./$(BLD_DIR)/test_small_world

$(BLD_DIR)/example_ws_generation: examples/example_ws_generation.c $(BLD_DIR)/libsmallworld.a | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lsmallworld -lm -o $@

$(BLD_DIR)/example_clustering: examples/example_clustering.c $(BLD_DIR)/libsmallworld.a | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lsmallworld -lm -o $@

$(BLD_DIR)/example_small_world_analysis: examples/example_small_world_analysis.c $(BLD_DIR)/libsmallworld.a | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lsmallworld -lm -o $@

examples: $(BLD_DIR)/example_ws_generation $(BLD_DIR)/example_clustering $(BLD_DIR)/example_small_world_analysis

$(BLD_DIR)/demo_visualize: demos/demo_visualize.c $(BLD_DIR)/libsmallworld.a | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lsmallworld -lm -o $@

demos: $(BLD_DIR)/demo_visualize

$(BLD_DIR)/bench_ws: benches/bench_ws.c $(BLD_DIR)/libsmallworld.a | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lsmallworld -lm -o $@

benches: $(BLD_DIR)/bench_ws
	./$(BLD_DIR)/bench_ws

clean:
	rm -rf $(BLD_DIR)
"""
with open(path, 'w') as f:
    f.write(content)
print('Makefile written')
