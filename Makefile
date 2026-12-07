# CBLAST: NCBI BLAST+ 2.17.0 core with a small C front end
#
#   make            build ./cblast and the tool links (Windows: copies)
#   make check      compare with the expected outputs in tests/expected
#   make compare REF_BIN=/path/to/ncbi-blast-2.17.0+/bin
#                   compare with NCBI BLAST+ on generated data (needs bash
#                   and python3)
#   make install PREFIX=/usr/local
#
# Needs only a C compiler (gcc or clang; MinGW-w64 on Windows) and make.

CC      ?= cc
# <NCBI BLAST+ version>-<n>: the n-th CBLAST release on that NCBI version
VERSION := 2.17.0-2
CFLAGS  ?= -O3
# 'override' keeps these when CFLAGS is given on the command line.
# -ffp-contract=off: no fused multiply-add, so floating point results (e-values,
# bit scores) match NCBI BLAST+ on every target (-march=native, ARM64).
# -ffunction-sections/-fdata-sections with the linker's dead-code removal
# drop the NCBI functions cblast never calls.
override CFLAGS += -std=gnu11 -ffp-contract=off -ffunction-sections \
                   -fdata-sections -Wall -Wno-unused-function
CPPFLAGS += -Incbi/include -DCBLAST_VERSION='"$(VERSION)"'
LDFLAGS ?=
LDLIBS  += -lm
PREFIX  ?= /usr/local

ifeq ($(OS),Windows_NT)
  # MinGW-w64: a static executable that needs no DLLs beyond Windows'
  EXE := .exe
  override LDFLAGS += -static -Wl,--gc-sections
  LINK_TOOL = cp -f $< $@
  INSTALL_TOOL = cp -f $(BIN) $(DESTDIR)$(PREFIX)/bin/$$t$(EXE)
else ifeq ($(shell uname -s),Darwin)
  EXE :=
  override LDFLAGS += -Wl,-dead_strip
  LDLIBS += -lpthread
  LINK_TOOL = ln -sf $< $@
  INSTALL_TOOL = ln -sf $(BIN) $(DESTDIR)$(PREFIX)/bin/$$t
else
  EXE :=
  override LDFLAGS += -Wl,--gc-sections
  LDLIBS += -lpthread
  LINK_TOOL = ln -sf $< $@
  INSTALL_TOOL = ln -sf $(BIN) $(DESTDIR)$(PREFIX)/bin/$$t
endif

TOOLS := makeblastdb blastdbcmd blastn blastp blastx tblastn tblastx

# NCBI core files (exactly the ones in BLAST+'s Makefile.blast.lib)
CORE := aa_ungapped blast_diagnostics blast_engine blast_extend \
        blast_filter blast_gapalign blast_hits blast_hspstream blast_itree \
        blast_kappa blast_lookup blast_aalookup blast_aascan blast_nalookup \
        blast_nascan blast_message blast_options blast_psi na_ungapped \
        blast_psi_priv blast_seg blast_seqsrc blast_setup blast_stat \
        blast_traceback blast_util gapinfo greedy_align \
        hspfilter_collector hspfilter_besthit hspfilter_culling \
        link_hsps lookup_util lookup_wrap matrix_freq_ratios \
        ncbi_std ncbi_math blast_encoding pattern phi_extend phi_gapalign \
        phi_lookup blast_parameters blast_posit blast_program blast_query_info \
        blast_tune blast_sw blast_dynarray split_query gencode_singleton \
        index_ungapped blast_traceback_mt_priv blast_hspstream_mt_utils boost_erf \
        jumper hspfilter_mapper spliced_hits
COMPO := compo_heap compo_mode_condition composition_adjustment \
         matrix_frequency_data nlm_linear_algebra optimize_target_freq \
         redo_alignment smith_waterman unified_pvalues

NCBI_SRCS := $(CORE:%=ncbi/src/core/%.c) \
             $(COMPO:%=ncbi/src/composition_adjustment/%.c) \
             ncbi/src/tables/raw_scoremat.c ncbi/src/shim/mt_lock.c \
             ncbi/src/shim/cb_thread.c ncbi/src/shim/cb_qsort.c
SRCS := $(wildcard src/*.c)

OBJDIR := build
NCBI_OBJS := $(NCBI_SRCS:%.c=$(OBJDIR)/%.o)
OBJS := $(SRCS:%.c=$(OBJDIR)/%.o)

BIN := cblast$(EXE)
TOOL_BINS := $(TOOLS:%=%$(EXE))

all: $(BIN) $(TOOL_BINS)

$(BIN): $(OBJS) $(NCBI_OBJS)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

$(TOOL_BINS): $(BIN)
	$(LINK_TOOL)

# the NCBI sources trigger a few harmless warnings; keep them quiet
$(OBJDIR)/ncbi/%.o: ncbi/%.c $(wildcard ncbi/include/cblast/*.h)
	@mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) $(CFLAGS) -w -c $< -o $@

$(OBJDIR)/src/%.o: src/%.c $(wildcard src/*.h)
	@mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

check: all
	sh tests/check.sh

compare: all
	bash tests/run_tests.sh $(REF_BIN)

install: all
	install -d $(DESTDIR)$(PREFIX)/bin
	install -m 755 $(BIN) $(DESTDIR)$(PREFIX)/bin/$(BIN)
	for t in $(TOOLS); do $(INSTALL_TOOL); done

clean:
	rm -rf $(OBJDIR) $(BIN) $(TOOL_BINS)

print-version:
	@echo $(VERSION)

.PHONY: all check compare install clean print-version
