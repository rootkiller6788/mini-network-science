# Makefile for mini-percolation-robustness-fragility
# Percolation Theory, Network Robustness & Fragility

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRCDIR   = src
TESTDIR  = tests
EXAMDIR  = examples
BUILDDIR = build

SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)

TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TESTDIR)/%.c=$(BUILDDIR)/%)

EXAMPLE_SRCS = $(wildcard $(EXAMDIR)/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:$(EXAMDIR)/%.c=$(BUILDDIR)/%)

.PHONY: all test examples clean

all: test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(BUILDDIR)/%: $(TESTDIR)/%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

# Example binaries: use full source filename as target name
$(BUILDDIR)/example_%: $(EXAMDIR)/example_%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

test: $(TEST_BINS)
	@echo "Running Percolation and Robustness Tests..."
	@for test_bin in $(TEST_BINS); do $$test_bin || exit 1; done
	@echo "All tests completed."

examples: $(EXAMPLE_BINS)
	@echo "Running Examples..."
	@for ex in $(EXAMPLE_BINS); do $$ex || exit 1; done
	@echo "All examples completed."

clean:
	rm -rf $(BUILDDIR)

help:
	@echo "Targets: all test examples clean"
