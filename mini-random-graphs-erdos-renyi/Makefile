# Makefile for mini-random-graphs-erdos-renyi
# Erdos-Renyi Random Graph Model

CC      := gcc
CFLAGS  := -std=c11 -Wall -Wextra -O2 -g
AR      := ar
ARFLAGS := rcs

INC_DIR := include
SRC_DIR := src
TST_DIR := tests
EXA_DIR := examples
BNC_DIR := benches
BLD_DIR := build

SRCS := $(SRC_DIR)/erdos_renyi_gen.c $(SRC_DIR)/graph_properties.c $(SRC_DIR)/random_graph_metrics.c $(SRC_DIR)/erdos_renyi_theorems.c
OBJS := $(SRCS:$(SRC_DIR)/%.c=$(BLD_DIR)/%.o)
LIB  := $(BLD_DIR)/liberdos_renyi.a

TEST_SRC := $(TST_DIR)/test_erdos_renyi.c
TEST_BIN := $(BLD_DIR)/test_erdos_renyi

EXAMPLE_SRCS := $(EXA_DIR)/example_phase_transition.c $(EXA_DIR)/example_giant_component.c $(EXA_DIR)/example_connectivity_threshold.c
EXAMPLE_BINS := $(EXAMPLE_SRCS:$(EXA_DIR)/%.c=$(BLD_DIR)/%)

HDRS := $(INC_DIR)/erdos_renyi.h $(INC_DIR)/random_graph_properties.h $(INC_DIR)/random_graph_metrics.h $(INC_DIR)/erdos_renyi_theorems.h

INCLUDES := -I$(INC_DIR)
LDFLAGS  := -lm

.PHONY: all clean test examples

all: $(LIB) test examples

$(LIB): $(OBJS)
	@mkdir -p $(BLD_DIR)
	$(AR) $(ARFLAGS) $@ $(OBJS)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c $(HDRS)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

test: $(TEST_BIN)
	@./$(TEST_BIN)

$(TEST_BIN): $(TEST_SRC) $(LIB)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lerdos_renyi -lm -o $@

examples: $(EXAMPLE_BINS)

$(BLD_DIR)/%: $(EXA_DIR)/%.c $(LIB)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lerdos_renyi -lm -o $@

clean:
	rm -rf $(BLD_DIR)

help:
	@echo "Erdos-Renyi Random Graph Model Build System"
	@echo "Targets: all, test, examples, clean"
