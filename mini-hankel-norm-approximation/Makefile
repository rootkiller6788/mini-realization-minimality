CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

SRCDIR   = src
TESTDIR  = tests
EXDIR    = examples
BUILDDIR = build

SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
LIB  = $(BUILDDIR)/libhankel.a

TESTS = $(wildcard $(TESTDIR)/*.c)
TESTBINS = $(TESTS:$(TESTDIR)/%.c=$(BUILDDIR)/%)

.PHONY: all clean test lib

all: lib test

lib: $(LIB)

test: $(TESTBINS)
	@echo Running tests...
	@for t in $(TESTBINS); do $$t || exit 1; done
	@echo All tests passed.

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

$(BUILDDIR)/test_%: $(TESTDIR)/test_%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BUILDDIR) -lhankel $(LDFLAGS) -o $@

clean:
	rm -rf $(BUILDDIR)

check:
	$(CC) $(CFLAGS) $(INCLUDES) -fsyntax-only $(SRCS)
	@echo Syntax check passed.
