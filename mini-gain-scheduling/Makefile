# Makefile for mini-gain-scheduling
# Builds libgain_schedule.a and runs tests
#
# Usage:
#   make          — build library and tests
#   make test     — build and run tests
#   make examples — build examples
#   make clean    — remove build artifacts

CC      = gcc
CFLAGS  = -Wall -Wextra -O2 -std=c99 -Iinclude
LDFLAGS = -Wl,--stack,16777216
AR      = ar rcs
RM      = rm -f

SRC_DIR   = src
INC_DIR   = include
TST_DIR   = tests
EXM_DIR   = examples
BLD_DIR   = build

SRCS = $(wildcard $(SRC_DIR)/*.c)
OBJS = $(SRCS:$(SRC_DIR)/%.c=$(BLD_DIR)/%.o)
LIB  = $(BLD_DIR)/libgain_schedule.a

TESTS    = $(wildcard $(TST_DIR)/*.c)
TEST_BIN = $(TESTS:$(TST_DIR)/%.c=$(BLD_DIR)/test_%)

EXAMPLES = $(wildcard $(EXM_DIR)/*.c)
EXM_BIN  = $(EXAMPLES:$(EXM_DIR)/%.c=$(BLD_DIR)/example_%)

.PHONY: all clean test examples

all: $(LIB)

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c | $(BLD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS)
	$(AR) $@ $^

# Test targets
$(BLD_DIR)/test_%: $(TST_DIR)/%.c $(LIB) | $(BLD_DIR)
	$(CC) $(CFLAGS) $(LDFLAGS) $< -L$(BLD_DIR) -lgain_schedule -lm -o $@

test: $(TEST_BIN)
	@for t in $(TEST_BIN); do echo "Running $$t..."; ./$$t && echo "  PASS" || echo "  FAIL"; done

# Example targets
$(BLD_DIR)/example_%: $(EXM_DIR)/%.c $(LIB) | $(BLD_DIR)
	$(CC) $(CFLAGS) $(LDFLAGS) $< -L$(BLD_DIR) -lgain_schedule -lm -o $@

examples: $(EXM_BIN)

clean:
	$(RM) -r $(BLD_DIR)

