# Mini Persistent Excitation — Makefile
# Builds the PE library and tests.
#
# Usage:
#   make          — build library and tests
#   make test     — build and run tests
#   make examples — build example programs
#   make clean    — remove build artifacts
#   make all      — build everything

CC      = gcc
CFLAGS  = -Wall -Wextra -O2 -std=c99
LDFLAGS = -lm
AR      = ar
ARFLAGS = rcs

SRC_DIR   = src
INC_DIR   = include
TEST_DIR  = tests
EXAM_DIR  = examples
BUILD_DIR = build
BENCH_DIR = benches
DEMOS_DIR = demos

# Source files
SRCS = $(wildcard $(SRC_DIR)/*.c)
OBJS = $(SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
LIB  = $(BUILD_DIR)/libpe.a

# Test files
TEST_SRCS = $(wildcard $(TEST_DIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TEST_DIR)/%.c=$(BUILD_DIR)/test_%)

# Example files
EXAM_SRCS = $(wildcard $(EXAM_DIR)/*.c)
EXAM_BINS = $(EXAM_SRCS:$(EXAM_DIR)/%.c=$(BUILD_DIR)/ex_%)

# Include flags
INCLUDES = -I$(INC_DIR)

.PHONY: all test examples clean build_dir

all: $(LIB) $(TEST_BINS) $(EXAM_BINS)

build_dir:
	@mkdir -p $(BUILD_DIR)

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | build_dir
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

# Test binaries link against the library
$(BUILD_DIR)/test_%: $(TEST_DIR)/%.c $(LIB) | build_dir
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BUILD_DIR) -lpe -lm -o $@

# Example binaries
$(BUILD_DIR)/ex_%: $(EXAM_DIR)/%.c $(LIB) | build_dir
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BUILD_DIR) -lpe -lm -o $@

# Direct object-based test (no lib needed)
$(BUILD_DIR)/test_%_obj: $(TEST_DIR)/%.c $(OBJS) | build_dir
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

test: $(TEST_BINS)
	@echo "=== Running Tests ==="
	@for t in $(TEST_BINS); do \
		echo "--- $$(basename $$t) ---"; \
		LD_LIBRARY_PATH=$(BUILD_DIR):$$LD_LIBRARY_PATH $$t || exit 1; \
	done
	@echo "=== All Tests Passed ==="

examples: $(EXAM_BINS)
	@echo "=== Running Examples ==="
	@for e in $(EXAM_BINS); do \
		echo "--- $$(basename $$e) ---"; \
		LD_LIBRARY_PATH=$(BUILD_DIR):$$LD_LIBRARY_PATH $$e; \
	done

clean:
	rm -rf $(BUILD_DIR)

# Help target
help:
	@echo "Mini Persistent Excitation Build System"
	@echo "  make          — build library and all programs"
	@echo "  make test     — build and run tests"
	@echo "  make examples — build and run examples"
	@echo "  make clean    — remove build directory"
