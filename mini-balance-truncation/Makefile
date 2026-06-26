CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude -Wno-misleading-indentation -Wno-unused-function -Wno-unused-parameter
LDFLAGS = -lm
LIB = build/libbalance_truncation.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRCS = $(wildcard tests/*.c)
TEST_BINS = $(patsubst tests/%.c,build/test_%,$(TEST_SRCS))
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/example_%,$(EXAMPLE_SRCS))
DEMO_SRCS = $(wildcard demos/*.c)
DEMO_BINS = $(patsubst demos/%.c,build/demo_%,$(DEMO_SRCS))
BENCH_SRCS = $(wildcard benches/*.c)
BENCH_BINS = $(patsubst benches/%.c,build/bench_%,$(BENCH_SRCS))

.PHONY: all builddir clean test examples demo bench

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all $(TEST_BINS)
	@for t in $(TEST_BINS); do echo "Running $$t..."; ./$$t || exit 1; done
	@echo "All tests passed."

build/test_%: tests/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lbalance_truncation $(LDFLAGS)

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/example_%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lbalance_truncation $(LDFLAGS)

demo: examples $(DEMO_BINS)
	@for d in $(DEMO_BINS); do echo "=== Running $$d ==="; ./$$d; echo ""; done

build/demo_%: demos/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lbalance_truncation $(LDFLAGS)

bench: all $(BENCH_BINS)
	@for b in $(BENCH_BINS); do echo "=== Running $$b ==="; ./$$b; echo ""; done

build/bench_%: benches/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lbalance_truncation $(LDFLAGS)

clean:
	rm -rf build
