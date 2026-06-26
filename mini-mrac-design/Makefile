# Makefile for mini-mrac-design
# Model Reference Adaptive Control (MRAC) Design Module

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c99 -Iinclude
LDFLAGS  = -lm

SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXDIR    = examples
BUILDDIR = build

SRCS     = $(wildcard $(SRCDIR)/*.c)
OBJS     = $(patsubst $(SRCDIR)/%.c, $(BUILDDIR)/%.o, $(SRCS))
TESTS    = $(TESTDIR)/test_mrac.c
EXAMPLES = $(wildcard $(EXDIR)/*.c)

.PHONY: all clean test examples

all: test examples

$(BUILDDIR)/%.o: $(SRCDIR)/%.c
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILDDIR)/test_mrac: $(OBJS) $(TESTS)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) $(TESTS) $(OBJS) -o $@ $(LDFLAGS)

test: $(BUILDDIR)/test_mrac
	@echo "=== Running MRAC Test Suite ==="
	./$(BUILDDIR)/test_mrac

examples: $(OBJS) $(EXAMPLES)
	@mkdir -p $(BUILDDIR)
	@for ex in $(EXAMPLES); do \
		name=$$(basename $$ex .c); \
		echo "Building example: $$name"; \
		$(CC) $(CFLAGS) $$ex $(OBJS) -o $(BUILDDIR)/$$name $(LDFLAGS); \
	done
	@echo "=== Running example: example_first_order ==="
	./$(BUILDDIR)/example_first_order

clean:
	rm -rf $(BUILDDIR)

help:
	@echo "mini-mrac-design Makefile"
	@echo "  make          Build and run tests + examples"
	@echo "  make test     Run test suite"
	@echo "  make examples Build and run first example"
	@echo "  make clean    Remove build artifacts"
