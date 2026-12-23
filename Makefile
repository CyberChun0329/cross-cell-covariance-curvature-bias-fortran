# Free-form Fortran 2018. All file names below are relative to the package root.
.DEFAULT_GOAL := run
FC = gfortran
MODE ?= release
B ?= $(if $(filter checked,$(MODE)),build-checked,build)
OUT ?= results
OMP ?= -fopenmp
export OMP_NUM_THREADS ?= $(if $(strip $(OMP)),4,1)
BASE = $(OMP) -std=f2018 -ffree-line-length-none -ffp-contract=off -J$(B) -I$(B)
ifneq ($(MODE),release)
ifneq ($(MODE),checked)
  $(error Unknown MODE $(MODE); choose release or checked)
endif
endif
ifeq ($(MODE),checked)
  FLAGS = $(BASE) -O0 -g -fcheck=all -finit-real=snan -ffpe-trap=invalid,zero,overflow -fbacktrace
else
  FLAGS = $(BASE) -O2
endif

CORE := $(sort $(wildcard src/[0-9][0-9]_*.f90))
NUM := $(foreach s,$(CORE),$(firstword $(subst _, ,$(notdir $(s)))))
PROGRAMS := $(addprefix $(B)/,$(NUM) enclosures experiments analysis engineering checks gls_precision gls_audit figures validate)
.PHONY: run build-all audit verify checked test FORCE
FORCE:
run: build-all
	@sh tests/run.sh "$(B)" "$(OUT)"

build-all: $(PROGRAMS)

$(B):
	mkdir -p "$@"

# Re-evaluate the build configuration on every invocation. Only change the
# stamp for a fresh directory. Reject configuration changes in an existing
# directory; this avoids timestamp races and mixed binaries in parallel builds.
$(B)/.build-config: FORCE | $(B)
	@{ printf '%s\n' 'MODE=$(MODE)' 'FC=$(FC)' 'FLAGS=$(FLAGS)'; \
	   command -v $(firstword $(FC)); $(FC) --version; } > "$@.tmp"
	@if test ! -e "$@"; then \
	   for file in $(PROGRAMS) $(B)/thermal_numerics.o $(B)/verification_math.o $(B)/inject; do \
	     if test -e "$$file"; then rm "$@.tmp"; echo "Untracked build artifacts; use a fresh B directory or remove $(B)." >&2; exit 1; fi; \
	   done; mv "$@.tmp" "$@"; \
	 elif cmp -s "$@.tmp" "$@"; then rm "$@.tmp"; \
	 else rm "$@.tmp"; echo "Build configuration changed; use a fresh B directory or remove $(B)." >&2; exit 1; fi

$(B)/thermal_numerics.o: src/thermal_numerics.f90 $(B)/.build-config | $(B)
	$(FC) $(FLAGS) -c $< -o $@

define core_program
$(B)/$(1): $(wildcard src/$(1)_*.f90) $(B)/thermal_numerics.o $(B)/.build-config | $(B)
	$$(FC) $$(FLAGS) $$(filter-out $(B)/.build-config,$$^) -o $$@
endef
$(foreach n,$(NUM),$(eval $(call core_program,$(n))))

$(B)/verification_math.o: verification/verification_math.f90 $(B)/.build-config | $(B)
	$(FC) $(FLAGS) -c $< -o $@

$(B)/checks $(B)/gls_precision: $(B)/%: verification/%.f90 $(B)/verification_math.o $(B)/.build-config | $(B)
	$(FC) $(FLAGS) $(filter-out $(B)/.build-config,$^) -o $@

$(B)/gls_audit: verification/gls_audit.f90 $(B)/thermal_numerics.o $(B)/verification_math.o $(B)/.build-config | $(B)
	$(FC) $(FLAGS) $(filter-out $(B)/.build-config,$^) -o $@

$(B)/engineering: analysis/engineering.f90 $(B)/thermal_numerics.o $(B)/.build-config | $(B)
	$(FC) $(FLAGS) $< $(B)/thermal_numerics.o -o $@
$(B)/analysis: analysis/analysis.f90 $(B)/.build-config | $(B)
	$(FC) $(FLAGS) $< -o $@
$(B)/figures: plots/figures.f90 $(B)/.build-config | $(B)
	$(FC) $(FLAGS) $< -o $@
$(B)/experiments: experiments/experiments.f90 $(B)/.build-config | $(B)
	$(FC) $(FLAGS) $< -o $@
$(B)/enclosures: cert/enclosures.f90 $(B)/.build-config | $(B)
	$(FC) $(FLAGS) -ftrapv $< -o $@
$(B)/validate: validation/validate.f90 $(sort $(wildcard validation/*.inc)) \
               $(B)/verification_math.o $(B)/.build-config | $(B)
	$(FC) $(FLAGS) $< $(B)/verification_math.o -o $@

# Keep the detailed test output with the build. Show the trace if a test fails.
define regression_tests
	@for group in reject producers grid_probe; do \
	  log="$(B)/$$group.log"; \
	  echo "Running tests/$$group.sh (details in $$log)"; \
	  sh "tests/$$group.sh" "$(B)" "$(OUT)" $(FC) $(FLAGS) > "$$log" 2>&1 || \
	    { cat "$$log" >&2; exit 1; }; \
	done
endef

# "make run audit" shares a single run. "make verify" only reads existing files.
audit: run $(B)/inject
	@sh tests/verify.sh "$(B)" "$(OUT)" "$(MODE)"
	$(regression_tests)
	@echo "Audit passed ($(MODE)). Results in $(OUT)/"

verify: $(B)/validate
	@sh tests/verify.sh "$(B)" "$(OUT)" "$(MODE)"

test: $(B)/08 $(B)/14 $(B)/validate $(B)/inject $(B)/figures $(B)/thermal_numerics.o
	$(regression_tests)
	@echo "Regression tests passed ($(MODE))."

checked:
	$(MAKE) MODE=checked B="$(if $(filter checked,$(MODE)),$(B),$(B)-checked)" OUT="$(OUT)-checked" audit

$(B)/inject: tests/inject.f90 $(B)/.build-config | $(B)
	$(FC) $(FLAGS) $< -o $@

# Optional independent reference calculations. Only this target needs MPFR.
REF := verification/references
MPFR_PREFIX ?= $(shell command -v brew >/dev/null && brew --prefix)
.PHONY: references
references: | $(B)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(if $(MPFR_PREFIX),-I"$(MPFR_PREFIX)/include") \
	    -c $(REF)/mpfr_io.c -o $(B)/mpfr_io.o
	$(FC) $(FLAGS) $(REF)/multiprecision.f90 $(REF)/high_precision.f90 $(REF)/quadrature.f90 \
	    $(REF)/references.f90 $(B)/mpfr_io.o $(LDFLAGS) $(if $(MPFR_PREFIX),-L"$(MPFR_PREFIX)/lib") \
	    -lmpfr -lgmp -o $(B)/references
	@awk -f $(REF)/stored.awk verification/checks.f90 verification/gls_precision.f90 \
	    validation/validate.f90 > $(B)/stored.txt
	@$(B)/references < $(B)/stored.txt

