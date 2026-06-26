# Makefile for mini-scale-free-barabasi-albert
# Barabási-Albert Scale-Free Network Model
#
# Reference: Barabási & Albert, Science 286, 509 (1999)
# Curriculum: L1-L6 Complete, L7-L9 Partial/Complete

CC      := gcc
CFLAGS  := -std=c11 -Wall -Wextra -O2 -g -Iinclude
LDFLAGS := -lm

SRCDIR  := src
INCDIR  := include
TSTDIR  := tests
EXMDIR  := examples
BUILDDIR := build
DEMDIR  := demos
BENDIR  := benches

# Source files
SRCS := $(wildcard $(SRCDIR)/*.c)
OBJS := $(patsubst $(SRCDIR)/%.c, $(BUILDDIR)/%.o, $(SRCS))

# Test files
TESTS := $(wildcard $(TSTDIR)/*.c)
TEST_BINS := $(patsubst $(TSTDIR)/%.c, $(BUILDDIR)/test_%, $(TESTS))

# Example files
EXAMPLES := $(wildcard $(EXMDIR)/*.c)
EXAMPLE_BINS := $(patsubst $(EXMDIR)/%.c, $(BUILDDIR)/example_%, $(EXAMPLES))

# Header files
HEADERS := $(wildcard $(INCDIR)/*.h)

.PHONY: all clean test examples demos benches check

all: $(OBJS) $(EXAMPLE_BINS)

$(BUILDDIR):
	@mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c $(HEADERS) | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Library (static)
$(BUILDDIR)/libscale_free.a: $(OBJS)
	ar rcs $@ $^

# Test binaries
$(BUILDDIR)/test_%: $(TSTDIR)/%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

# Example binaries
$(BUILDDIR)/example_%: $(EXMDIR)/%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

test: $(TEST_BINS)
	@echo "=== Running all tests ==="
	@passed=0; total=0; \
	for t in $(TEST_BINS); do \
		total=$$((total+1)); \
		if $$t; then \
			echo "PASS: $$t"; \
			passed=$$((passed+1)); \
		else \
			echo "FAIL: $$t"; \
		fi; \
	done; \
	echo "=== $$passed / $$total tests passed ==="; \
	if [ $$passed -eq $$total ]; then \
		echo "ALL TESTS PASSED"; \
	else \
		echo "SOME TESTS FAILED"; \
		exit 1; \
	fi

examples: $(EXAMPLE_BINS)
	@echo "=== Running all examples ==="
	@for e in $(EXAMPLE_BINS); do \
		echo "--- $$e ---"; \
		$$e; \
		echo ""; \
	done

demos: $(BUILDDIR)/demo_ba_generation $(BUILDDIR)/demo_robustness

$(BUILDDIR)/demo_%: $(DEMDIR)/%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

benches: $(BUILDDIR)/bench_ba_generation

$(BUILDDIR)/bench_%: $(BENDIR)/%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

# Quick check: compile all sources to object files (no linking needed)
check: $(OBJS)
	@echo "=== Compilation check passed ==="
	@echo "Source files compiled: $(words $(SRCS))"
	@echo "Object files: $(words $(OBJS))"
	@echo "Headers: $(words $(HEADERS))"

# Line count for compliance checking
lines:
	@echo "include/ lines: $$(cat $(INCDIR)/*.h 2>/dev/null | wc -l)"
	@echo "src/ lines:     $$(cat $(SRCDIR)/*.c 2>/dev/null | wc -l)"
	@echo "total:          $$(cat $(INCDIR)/*.h $(SRCDIR)/*.c 2>/dev/null | wc -l)"

clean:
	rm -rf $(BUILDDIR)
	rm -f *.exe
