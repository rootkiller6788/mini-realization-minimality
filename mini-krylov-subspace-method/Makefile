CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O0 -g
INCLUDES = -Iinclude
LDFLAGS = -lm

SRCS = src/krylov_core.c src/krylov_arnoldi.c src/krylov_lanczos.c        src/krylov_moment_matching.c src/krylov_projection.c        src/krylov_rational.c src/krylov_lyapunov.c
TEST_SRC = tests/test_krylov.c
EXAMPLE1 = examples/example1_model_reduction.c
EXAMPLE2 = examples/example2_eigenvalue.c
EXAMPLE3 = examples/example3_linear_system.c
APP_SRC = src/krylov_applications.c

BUILDDIR = build

.PHONY: all test examples apps clean

all: test

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

test: $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $(SRCS) $(TEST_SRC) $(LDFLAGS) -o $(BUILDDIR)/test_krylov
	./$(BUILDDIR)/test_krylov

example1: $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $(SRCS) $(EXAMPLE1) $(LDFLAGS) -o $(BUILDDIR)/example1
	./$(BUILDDIR)/example1

example2: $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $(SRCS) $(EXAMPLE2) $(LDFLAGS) -o $(BUILDDIR)/example2
	./$(BUILDDIR)/example2

example3: $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $(SRCS) $(EXAMPLE3) $(LDFLAGS) -o $(BUILDDIR)/example3
	./$(BUILDDIR)/example3

examples: example1 example2 example3

apps: $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $(SRCS) $(APP_SRC) $(LDFLAGS) -o $(BUILDDIR)/krylov_apps
	./$(BUILDDIR)/krylov_apps

clean:
	rm -rf $(BUILDDIR)
