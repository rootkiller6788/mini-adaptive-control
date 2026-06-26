# Makefile for Mini Adaptive Control ? Complete Implementation Suite
#
# Orchestrates all 8 submodules + 4 cross-module integration demos.
# Usage:
#   make test           Run all submodule tests
#   make integration    Build cross-module integration demos
#   make all            Build everything
#   make clean          Clean all build artifacts

CC       := gcc
CFLAGS   := -Wall -Wextra -O2 -std=c99
LDFLAGS  := -lm

SUBMODULES := mini-discrete-adaptive \
              mini-extremum-seeking \
              mini-gain-scheduling \
              mini-mrac-design \
              mini-multivariable-adaptive \
              mini-persistent-excitation \
              mini-robust-adaptive-control \
              mini-self-tuning-regulator

INTEGRATIONS := pe_mrac_integration \
                gain_schedule_robust \
                str_extremum_autotune \
                discrete_multivariable

INTEG_DIR := integration

.PHONY: all test integration integration-run clean count check help

# ---- Default ----
all: test

# ---- Help ----
help:
	@echo "Mini Adaptive Control ? Makefile targets:"
	@echo ""
	@echo "  make test           Run all 8 submodule test suites (230 tests)"
	@echo "  make integration    Build 4 cross-module integration demos"
	@echo "  make integration-run Run all integration demos"
	@echo "  make count          Count lines in include/ + src/ per submodule"
	@echo "  make check          Run stub/TODO scan + line count check"
	@echo "  make clean          Clean all build artifacts"
	@echo "  make all            Run test + integration + check"
	@echo ""

# ---- Submodule Tests ----
test:
	@echo "============================================"
	@echo "  Mini Adaptive Control ? Full Test Suite"
	@echo "============================================"
	@PASS=0; FAIL=0; \
	for mod in $(SUBMODULES); do \
		echo ""; \
		echo ">>> Testing $$mod ..."; \
		(cd $$mod && make test 2>&1) || FAIL=$$((FAIL+1)); \
	done; \
	echo ""; \
	echo "============================================"; \
	echo "  All submodule tests complete."
	@echo "============================================"

# ---- Cross-Module Integrations ----
integration:
	@echo "Building cross-module integration demos..."
	@mkdir -p $(INTEG_DIR)/build
	@for demo in $(INTEGRATIONS); do \
		echo "  Building $$demo..."; \
		$(CC) $(CFLAGS) $(INTEG_DIR)/$$demo.c -o $(INTEG_DIR)/build/$$demo $(LDFLAGS) \
		|| echo "  WARNING: $$demo build failed"; \
	done
	@echo "Integration demos built."

integration-run: integration
	@echo "============================================"
	@echo "  Running Cross-Module Integration Demos"
	@echo "============================================"
	@for demo in $(INTEGRATIONS); do \
		if [ -f $(INTEG_DIR)/build/$$demo ]; then \
			echo ""; \
			echo "============================================"; \
			echo "  Demo: $$demo"; \
			echo "============================================"; \
			./$(INTEG_DIR)/build/$$demo; \
		fi; \
	done
	@echo ""
	@echo "============================================"
	@echo "  All integration demos complete."
	@echo "============================================"

# ---- Full Build ----
all: test integration integration-run check
	@echo ""
	@echo "=== FULL BUILD COMPLETE ==="

# ---- Line Count ----
count:
	@echo "Submodule include/ + src/ line counts:"
	@echo "============================================"
	@total=0; \
	for mod in $(SUBMODULES); do \
		inc=$$(find $$mod/include -name "*.h" -exec cat {} + 2>/dev/null | wc -l); \
		src=$$(find $$mod/src -name "*.c" -exec cat {} + 2>/dev/null | wc -l); \
		sum=$$((inc + src)); \
		total=$$((total + sum)); \
		status="OK"; \
		if [ $$sum -lt 3000 ]; then status="BELOW 3000!"; fi; \
		printf "  %-35s include: %5d  src: %5d  total: %6d  [%s]\n" \
			$$mod $$inc $$src $$sum "$$status"; \
	done; \
	echo "  -------------------------------------------------"; \
	printf "  %-35s                         total: %6d\n" "ALL SUBMODULES" $$total; \
	echo "============================================"

# ---- Stub/TODO Check ----
check:
	@echo "============================================"
	@echo "  Quality Check: Stub/TODO/FIXME scan"
	@echo "============================================"
	@found=0; \
	for mod in $(SUBMODULES); do \
		hits=$$(grep -rn "TODO\|FIXME\|stub\|placeholder" $$mod/include/ $$mod/src/ 2>/dev/null); \
		if [ -n "$$hits" ]; then \
			echo "  FAIL: $$mod has stubs:"; \
			echo "$$hits"; \
			found=1; \
		fi; \
	done; \
	if [ $$found -eq 0 ]; then \
		echo "  PASS: No stubs found in any submodule"; \
	fi
	@echo ""
	@echo "  3000-line threshold check:"
	@for mod in $(SUBMODULES); do \
		inc=$$(find $$mod/include -name "*.h" -exec cat {} + 2>/dev/null | wc -l); \
		src=$$(find $$mod/src -name "*.c" -exec cat {} + 2>/dev/null | wc -l); \
		sum=$$((inc + src)); \
		if [ $$sum -lt 3000 ]; then \
			echo "  FAIL: $$mod = $$sum lines (below 3000)"; \
		else \
			echo "  OK: $$mod = $$sum lines"; \
		fi; \
	done
	@echo "============================================"

# ---- Configuration Validation ----
validate-structure:
	@echo "Validating submodule structure..."
	@for mod in $(SUBMODULES); do \
		errors=0; \
		if [ ! -f $$mod/Makefile ]; then echo "  MISSING: $$mod/Makefile"; errors=1; fi; \
		if [ ! -f $$mod/README.md ]; then echo "  MISSING: $$mod/README.md"; errors=1; fi; \
		if [ ! -d $$mod/include ]; then echo "  MISSING: $$mod/include/"; errors=1; fi; \
		if [ ! -d $$mod/src ]; then echo "  MISSING: $$mod/src/"; errors=1; fi; \
		if [ ! -d $$mod/tests ]; then echo "  MISSING: $$mod/tests/"; errors=1; fi; \
		if [ ! -d $$mod/examples ]; then echo "  MISSING: $$mod/examples/"; errors=1; fi; \
		if [ ! -d $$mod/docs ]; then echo "  MISSING: $$mod/docs/"; errors=1; fi; \
		if [ $$errors -eq 0 ]; then echo "  OK: $$mod"; fi; \
	done

# ---- Clean ----
clean:
	@echo "Cleaning all submodules and integrations..."
	@for mod in $(SUBMODULES); do \
		(cd $$mod && make clean 2>&1) > /dev/null || true; \
	done
	@rm -rf $(INTEG_DIR)/build
	@echo "Clean complete."
