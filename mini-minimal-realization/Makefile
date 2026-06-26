# Makefile for mini-minimal-realization
# Builds the minimal realization library and all tests/examples

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXAMPLEDIR = examples
DEMODIR  = demos
BENCHDIR = benches
BUILDDIR = build

# Source files
SRCS = $(SRCDIR)/state_space.c \
       $(SRCDIR)/controllability_analysis.c \
       $(SRCDIR)/observability_analysis.c \
       $(SRCDIR)/kalman_decomposition.c \
       $(SRCDIR)/hankel_realization.c \
       $(SRCDIR)/balanced_realization.c \
       $(SRCDIR)/minimal_realization_core.c

OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)

# Library
LIB = $(BUILDDIR)/libminimal_realization.a

# Test programs
TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TESTDIR)/%.c=$(BUILDDIR)/test_%)

# Example programs
EXAMPLE_SRCS = $(wildcard $(EXAMPLEDIR)/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/example_%)

# Demo programs
DEMO_SRCS = $(wildcard $(DEMODIR)/*.c)
DEMO_BINS = $(DEMO_SRCS:$(DEMODIR)/%.c=$(BUILDDIR)/demo_%)

# Benchmark programs
BENCH_SRCS = $(wildcard $(BENCHDIR)/*.c)
BENCH_BINS = $(BENCH_SRCS:$(BENCHDIR)/%.c=$(BUILDDIR)/bench_%)

.PHONY: all clean test tests examples demos benches lib

all: lib tests examples

lib: $(LIB)

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

# Library
$(LIB): $(OBJS) | $(BUILDDIR)
	$(AR) $(ARFLAGS) $@ $^

$(BUILDDIR)/%.o: $(SRCDIR)/%.c $(INCDIR)/*.h | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Tests
test: tests

tests: $(TEST_BINS)
	@echo "========== Running Tests =========="
	@for t in $(TEST_BINS); do echo "--- $$(basename $$t) ---"; ./$$t && echo "PASS" || echo "FAIL"; echo; done
	@echo "========== Tests Complete =========="

$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lminimal_realization $(LDFLAGS) -o $@

# Examples
examples: $(EXAMPLE_BINS)
	@echo "========== Running Examples =========="
	@for e in $(EXAMPLE_BINS); do echo "--- $$(basename $$e) ---"; ./$$e || echo "FAIL"; echo; done
	@echo "========== Examples Complete =========="

$(BUILDDIR)/example_%: $(EXAMPLEDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lminimal_realization $(LDFLAGS) -o $@

# Demos
demos: $(DEMO_BINS)
	@for d in $(DEMO_BINS); do echo "--- $$(basename $$d) ---"; ./$$d || true; echo; done

$(BUILDDIR)/demo_%: $(DEMODIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lminimal_realization $(LDFLAGS) -o $@

# Benchmarks
benches: $(BENCH_BINS)
	@for b in $(BENCH_BINS); do echo "--- $$(basename $$b) ---"; ./$$b; echo; done

$(BUILDDIR)/bench_%: $(BENCHDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lminimal_realization $(LDFLAGS) -o $@

# Test individual components
test-state-space: $(BUILDDIR)/test_state_space
	./$(BUILDDIR)/test_state_space

test-controllability: $(BUILDDIR)/test_controllability
	./$(BUILDDIR)/test_controllability

test-observability: $(BUILDDIR)/test_observability
	./$(BUILDDIR)/test_observability

test-kalman: $(BUILDDIR)/test_kalman_decomposition
	./$(BUILDDIR)/test_kalman_decomposition

test-minimal: $(BUILDDIR)/test_minimal_realization
	./$(BUILDDIR)/test_minimal_realization

# Line count check
count:
	@echo "include/ lines:"
	@cat include/*.h | wc -l
	@echo "src/ lines:"
	@cat src/*.c | wc -l
	@echo "Total include/ + src/ lines:"
	@cat include/*.h src/*.c | wc -l

# Clean
clean:
	rm -rf $(BUILDDIR)

# Help
help:
	@echo "Targets:"
	@echo "  all       - Build library, tests, and examples (default)"
	@echo "  lib       - Build static library only"
	@echo "  tests     - Build and run all tests"
	@echo "  examples  - Build and run all examples"
	@echo "  demos     - Build and run demos"
	@echo "  benches   - Build and run benchmarks"
	@echo "  count     - Display line counts"
	@echo "  clean     - Remove build artifacts"
