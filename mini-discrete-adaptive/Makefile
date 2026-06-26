# Makefile for mini-discrete-adaptive
# Discrete-Time Adaptive Control Library
#
# Refs:
#   Astrom & Wittenmark (1995). Adaptive Control. Addison-Wesley.
#   Goodwin & Sin (1984). Adaptive Filtering, Prediction and Control.
#   Landau, Lozano & M'Saad (1998). Adaptive Control. Springer.
#   Narendra & Annaswamy (1989). Stable Adaptive Systems.
#   Ioannou & Sun (1996). Robust Adaptive Control.

CC = gcc
AR = ar
CFLAGS = -std=c99 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
ARFLAGS = rcs

SRCDIR = src
INCDIR = include
TESTDIR = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(SRCDIR)/dac_core.c $(SRCDIR)/dac_mrac.c $(SRCDIR)/dac_rls.c $(SRCDIR)/dac_str.c
OBJS = $(BUILDDIR)/dac_core.o $(BUILDDIR)/dac_mrac.o $(BUILDDIR)/dac_rls.o $(BUILDDIR)/dac_str.o
HEADERS = $(INCDIR)/dac_core.h $(INCDIR)/dac_mrac.h $(INCDIR)/dac_rls.h $(INCDIR)/dac_str.h
LIBRARY = $(BUILDDIR)/libdac.a

TESTS = $(TESTDIR)/test_dac.c
TESTBIN = $(BUILDDIR)/test_dac

EXAMPLES = $(EXAMPLEDIR)/example_mrac.c $(EXAMPLEDIR)/example_str.c $(EXAMPLEDIR)/example_gpc.c
EXAMPLEBINS = $(BUILDDIR)/example_mrac $(BUILDDIR)/example_str $(BUILDDIR)/example_gpc

.PHONY: all clean test examples rebuild

all: $(LIBRARY) test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/dac_core.o: $(SRCDIR)/dac_core.c $(HEADERS) | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILDDIR)/dac_mrac.o: $(SRCDIR)/dac_mrac.c $(HEADERS) | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILDDIR)/dac_rls.o: $(SRCDIR)/dac_rls.c $(HEADERS) | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILDDIR)/dac_str.o: $(SRCDIR)/dac_str.c $(HEADERS) | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIBRARY): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

test: $(TESTBIN)
	@echo === Running Tests ===
	./$(TESTBIN)
	@echo === All Tests Passed ===

$(TESTBIN): $(LIBRARY) $(TESTS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(TESTS) -L$(BUILDDIR) -ldac $(LDFLAGS) -o $@

examples: $(EXAMPLEBINS)

$(BUILDDIR)/example_mrac: $(LIBRARY) $(EXAMPLEDIR)/example_mrac.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(EXAMPLEDIR)/example_mrac.c -L$(BUILDDIR) -ldac $(LDFLAGS) -o $@

$(BUILDDIR)/example_str: $(LIBRARY) $(EXAMPLEDIR)/example_str.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(EXAMPLEDIR)/example_str.c -L$(BUILDDIR) -ldac $(LDFLAGS) -o $@

$(BUILDDIR)/example_gpc: $(LIBRARY) $(EXAMPLEDIR)/example_gpc.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(EXAMPLEDIR)/example_gpc.c -L$(BUILDDIR) -ldac $(LDFLAGS) -o $@

clean:
	rm -rf $(BUILDDIR)

rebuild: clean all
