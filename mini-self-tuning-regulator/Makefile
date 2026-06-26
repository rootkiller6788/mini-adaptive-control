CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2 -g -Iinclude
LDFLAGS = -lm
SRCDIR = src
INCDIR = include
TSTDIR = tests
EXMDIR = examples
BNDIR = benches
BLDDIR = build

SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(patsubst $(SRCDIR)/%.c,$(BLDDIR)/%.o,$(SRCS))
TESTS = $(wildcard $(TSTDIR)/*.c)
TESTBINS = $(patsubst $(TSTDIR)/%.c,$(BLDDIR)/test_%,$(TESTS))
EXAMPLES = $(wildcard $(EXMDIR)/*.c)
EXAMPLEBINS = $(patsubst $(EXMDIR)/%.c,$(BLDDIR)/example_%,$(EXAMPLES))
BENCHES = $(wildcard $(BNDIR)/*.c)
BENCHBINS = $(patsubst $(BNDIR)/%.c,$(BLDDIR)/bench_%,$(BENCHES))

.PHONY: all test examples bench clean check

all: $(OBJS)

check: all $(TESTBINS) $(EXAMPLEBINS)
	@for t in $(TESTBINS); do echo "--- $$t ---"; $$t || echo "FAILED: $$t"; done

test: $(TESTBINS)
	@for t in $(TESTBINS); do echo "--- $$t ---"; $$t || echo "FAILED: $$t"; done

examples: $(EXAMPLEBINS)
	@for e in $(EXAMPLEBINS); do echo "--- $$e ---"; $$e; done

bench: $(BENCHBINS)
	@for b in $(BENCHBINS); do echo "--- $$b ---"; $$b; done

$(BLDDIR)/%.o: $(SRCDIR)/%.c
	mkdir -p $(BLDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BLDDIR)/test_%: $(TSTDIR)/%.c $(OBJS)
	mkdir -p $(BLDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

$(BLDDIR)/example_%: $(EXMDIR)/%.c $(OBJS)
	mkdir -p $(BLDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

$(BLDDIR)/bench_%: $(BNDIR)/%.c $(OBJS)
	mkdir -p $(BLDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

linecount:
	@echo "=== Line count ==="
	@echo "include/:" && find include -name "*.h" -exec cat {} + | wc -l
	@echo "src/:" && find src -name "*.c" -exec cat {} + | wc -l

clean:
	rm -rf build/*.o build/test_* build/example_* build/bench_*
