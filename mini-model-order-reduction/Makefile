# Makefile — mini-model-order-reduction
# Compiles library, tests, and examples

CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm

SRC = src/mor_core.c src/mor_balanced.c src/mor_krylov.c       src/mor_pod.c src/mor_modal.c
OBJ = $(SRC:.c=.o)
LIB = build/libmor.a

TEST_SRC = tests/test_mor.c
TEST_BIN = build/test_mor

EX_HEAT = examples/example_heat_equation
EX_SPRING = examples/example_mass_spring
EX_RLC = examples/example_rlc_circuit

.PHONY: all clean test examples lib

all: lib test examples

lib: $(LIB)

$(LIB): $(OBJ)
	@mkdir -p build
	ar rcs $@ $^

%.o: %.c
	@mkdir -p build
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(TEST_SRC) $(LIB)
	@mkdir -p build
	$(CC) $(CFLAGS) $< -Lbuild -lmor -o $@ $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

$(EX_HEAT): examples/example_heat_equation.c $(LIB)
	$(CC) $(CFLAGS) $< -Lbuild -lmor -o $@ $(LDFLAGS)

$(EX_SPRING): examples/example_mass_spring.c $(LIB)
	$(CC) $(CFLAGS) $< -Lbuild -lmor -o $@ $(LDFLAGS)

$(EX_RLC): examples/example_rlc_circuit.c $(LIB)
	$(CC) $(CFLAGS) $< -Lbuild -lmor -o $@ $(LDFLAGS)

examples: $(EX_HEAT) $(EX_SPRING) $(EX_RLC)

run-examples: examples
	./$(EX_HEAT)
	./$(EX_SPRING)
	./$(EX_RLC)

clean:
	rm -rf build src/*.o
	rm -f $(EX_HEAT) $(EX_SPRING) $(EX_RLC)
