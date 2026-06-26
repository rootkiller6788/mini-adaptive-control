# Makefile for mini-extremum-seeking
# Extremum Seeking Control - Model-free real-time optimization
# Reference: Krstic & Wang (2000), Ariyur & Krstic (2003), Tan et al. (2010)

CC       := gcc
CFLAGS   := -std=c99 -Wall -Wextra -O2 -g
INCLUDES := -Iinclude
LDFLAGS  := -lm

SRCDIR   := src
INCDIR   := include
TESTDIR  := tests
EXAMDIR  := examples
BENCHDIR := benches
BUILDDIR := build

SRCS := $(wildcard $(SRCDIR)/*.c)
OBJS := $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)

TESTS := $(wildcard $(TESTDIR)/*.c)
TEST_BINS := $(TESTS:$(TESTDIR)/%.c=$(BUILDDIR)/test_%)

EXAMPLES := $(wildcard $(EXAMDIR)/*.c)
EXAMPLE_BINS := $(EXAMPLES:$(EXAMDIR)/%.c=$(BUILDDIR)/example_%)

BENCHES := $(wildcard $(BENCHDIR)/*.c)
BENCH_BINS := $(BENCHES:$(BENCHDIR)/%.c=$(BUILDDIR)/bench_%)

.PHONY: all clean test examples bench check

all: $(OBJS) test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

test: $(TEST_BINS)
	@for t in $(TEST_BINS); do echo "--- $$t ---"; $$t && echo "PASS: $$t" || echo "FAIL: $$t"; done

$(BUILDDIR)/example_%: $(EXAMDIR)/%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

examples: $(EXAMPLE_BINS)
	@for e in $(EXAMPLE_BINS); do echo "--- $$e ---"; $$e; done

check:
	@echo "Line count:" && find . -path "*/include/*.h" -o -path "*/src/*.c" | xargs cat | wc -l
	@echo "Filler scan:" && grep -rn "_fn[0-9]\|_aux[0-9]\|_ext[0-9][^a-zA-Z]" include/ src/ 2>/dev/null || echo "PASS: No filler"
	@echo "Stub scan:" && grep -rn "TODO\|FIXME\|placeholder\|stub" include/ src/ 2>/dev/null || echo "PASS: No stubs"

clean:
	rm -rf $(BUILDDIR)
