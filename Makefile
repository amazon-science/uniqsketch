# The compiler and its flags are taken from the environment or from the command
# line, as a packager gives them (conda-build, a distribution's build system):
#   CXX        the compiler alone [g++]; the standard is in STD, so CXX=clang++
#              keeps C++17, and CXX="g++ -std=c++17" works as well
#   CXXFLAGS   flags of the three tools [-O3]; a value given replaces the -O3, so
#              it has to carry its own -O; a value of nothing but blanks (a
#              shell's `export CXXFLAGS=`) is the default, not a build at -O0
#   CPPFLAGS   preprocessor flags, added after this file's own (-I$PREFIX/include)
#   LDFLAGS    linker flags, added before -lz (-L$PREFIX/lib)
#   TESTFLAGS  flags of the test suites, which do not take CXXFLAGS [-O1]; they
#              follow CXX, so they override an -O given with CXX
#   PREFIX     `make install` copies the tools to $(DESTDIR)$(PREFIX)/bin [/usr/local]
CXX ?= g++
# The last compile flag of every line, so that C++17 holds whatever CXX, CXXFLAGS
# and CPPFLAGS carry: a toolchain's CXXFLAGS may name a standard (conda's GCC
# activation does), and with -std=c++14 there and STD before it, uniqsketch and
# querysketch do not compile. Another standard is given with STD=.
STD = -std=c++17
# `?=` alone kept an empty CXXFLAGS from the environment, and the tools were built
# without an -O (five times slower on a query of a large index) and nothing said.
ifeq ($(strip $(CXXFLAGS)),)
override CXXFLAGS = -O3
endif
# -pthread: the query engine parses reads on std::threads (QuerySketchUtil.hpp).
OWNFLAGS = -Ivendor -pthread
INCLUDEPATH=-Iinclude
LIBPATH=-lz
# For the tools and for the suites that run parallel code. `make OPENMP=` builds
# all of them without OpenMP; -t is then accepted and changes next to nothing.
OPENMP = -fopenmp
# What the three tools are compiled with, in a variable of its own so that it can
# be replaced whole: the sanitizer job of .github/workflows/ci.yml gives its -O1
# with CXX and passes OPTFLAGS=-fopenmp, so that no -O3 follows the -O1.
OPTFLAGS = $(CXXFLAGS) $(OPENMP)
# When -O1 was set for the seven suites (73415d0, 29 November 2026; g++ 7.3.1,
# four CPUs) they took 13 to 14 s longer to compile at -O1 than without
# optimisation and 22 to 25 s less to run, and at -O2 28 to 30 s longer to
# compile and 25 to 27 s less to run. The suites have grown since.
TESTFLAGS ?= -O1
PREFIX ?= /usr/local

all:bin_dir uniqsketch querysketch comparesketch

uniqsketch_SOURCES = src/uniqsketch.cpp

querysketch_SOURCES = src/querysketch.cpp

comparesketch_SOURCES = src/comparesketch.cpp

bin_dir:
	mkdir -p bin

# bin_dir is an order-only prerequisite of each tool, so that one tool target
# alone (`make querysketch` in a fresh clone) has bin/ to link into.
uniqsketch:$(uniqsketch_SOURCES) | bin_dir
	$(CXX) $(OPTFLAGS) $(OWNFLAGS) $(INCLUDEPATH) $(CPPFLAGS) $(STD) -o bin/$@ $^ $(LDFLAGS) $(LIBPATH)

querysketch:$(querysketch_SOURCES) | bin_dir
	$(CXX) $(OPTFLAGS) $(OWNFLAGS) $(INCLUDEPATH) $(CPPFLAGS) $(STD) -o bin/$@ $^ $(LDFLAGS) $(LIBPATH)

# comparesketch alone is compiled with GCC's --param inline-unit-growth=25 where
# the compiler's own value is lower: 20 with g++ 7.3.1, which gets it; 40 with
# GCC 10.5, which gets nothing, as Clang does, which has no such parameter (the
# compiler is asked, with -Q --help=params). At 20, g++ 7.3.1 left the step that
# ntHashIterator takes once a k-mer out of the two loops over a reference's
# k-mers (CompareSketchUtil.hpp) from the commit on that compiles the tools' own
# reader of their files (GzInput.hpp) into the unit, and comparesketch took 5 to
# 8 % longer. 25 is what the unit could grow by before that reader was in it. It
# stands before OPTFLAGS, so a value given with CXXFLAGS is the one that holds.
COMPARE_GROWTH = $(shell $(CXX) -Q --help=params 2>/dev/null | awk '/inline-unit-growth/ { for (i = 2; i <= NF; i++) if ($$i ~ /^[0-9]+$$/) { if ($$i < 25) print "--param inline-unit-growth=25"; exit } }')

comparesketch:$(comparesketch_SOURCES) | bin_dir
	$(CXX) $(COMPARE_GROWTH) $(OPTFLAGS) $(OWNFLAGS) $(INCLUDEPATH) $(CPPFLAGS) $(STD) -o bin/$@ $^ $(LDFLAGS) $(LIBPATH)

# Runs the partitioned group scan against the serial one, so it needs OpenMP.
uniqsketchtest: test/uniqsketchtest.cpp
	$(CXX) $(TESTFLAGS) $(INCLUDEPATH) $(OWNFLAGS) $(CPPFLAGS) $(OPENMP) $(STD) -o test/$@ $^ $(LDFLAGS) $(LIBPATH)

# Sorts index keys with parallelSort, whose bucketed path is taken on two or more
# OpenMP threads only, so it needs OpenMP. The suite does not compile without it
# unless it is told that OpenMP is left out on purpose (`make OPENMP=`): a rule
# that lost the flag would pass on std::sort alone, as this one did without it.
querysketchtest: test/querysketchtest.cpp
	$(CXX) $(TESTFLAGS) $(INCLUDEPATH) $(OWNFLAGS) $(CPPFLAGS) $(OPENMP) $(if $(strip $(OPENMP)),,-DUNIQSKETCH_TEST_WITHOUT_OPENMP) $(STD) -o test/$@ $^ $(LDFLAGS) $(LIBPATH)

bloomfiltertest: test/bloomfiltertest.cpp
	$(CXX) $(TESTFLAGS) $(INCLUDEPATH) $(OWNFLAGS) $(CPPFLAGS) $(STD) -o test/$@ $^ $(LDFLAGS)

# Checks the row order of identifyDifference on several threads, so it needs OpenMP.
comparesketchtest: test/comparesketchtest.cpp
	$(CXX) $(TESTFLAGS) $(INCLUDEPATH) $(OWNFLAGS) $(CPPFLAGS) $(OPENMP) $(STD) -o test/$@ $^ $(LDFLAGS) $(LIBPATH)

# Builds a within-group sketch in-process (parallel job lists), so it needs OpenMP.
treesketchtest: test/treesketchtest.cpp
	$(CXX) $(TESTFLAGS) $(INCLUDEPATH) $(OWNFLAGS) $(CPPFLAGS) $(OPENMP) $(STD) -o test/$@ $^ $(LDFLAGS) $(LIBPATH)

headerstest: test/headerstest.cpp
	$(CXX) $(TESTFLAGS) $(INCLUDEPATH) $(OWNFLAGS) $(CPPFLAGS) $(STD) -o test/$@ $^ $(LDFLAGS) $(LIBPATH)

# End-to-end: builds an index and queries it in-process, so it needs OpenMP like
# the real tools (the pipeline functions carry omp pragmas).
e2etest: test/e2etest.cpp
	$(CXX) $(TESTFLAGS) $(INCLUDEPATH) $(OWNFLAGS) $(CPPFLAGS) $(OPENMP) $(STD) -o test/$@ $^ $(LDFLAGS) $(LIBPATH)

# Rule-stack test of the tree query, through the binaries: runTreeQuery lives in
# src/querysketch.cpp, where no in-process suite can call it. Generates 30
# synthetic genomes and their reads, builds a tree index of 19 of them, three of
# seven others, with two thresholds, with one and with two that part them alike,
# and two of those seven with two more, with two thresholds and with three,
# makes seven copies of each of those five from its files, and checks 275
# queries against test/tree_rules/expected.tsv (about 28 s; needs python3; the
# two other genomes are for the builds with --run-margin). Its last stage runs
# command lines of all three tools that main() has to refuse.
# The tools are file targets here, so they are rebuilt only when a source is
# newer than the binary (the uniqsketch and querysketch targets always compile).
# The file targets wait for `all` or a tool target named in the same call and
# leave the tool to it. Under -j they otherwise ran beside it: `make -j4 all
# test` started this test before bin/uniqsketch was linked, `make -j4 all
# install` copied what bin/ held before the call, and in a tree without bin/
# each tool was compiled twice at the same time.
BUILT_BY_GOALS = $(filter all uniqsketch querysketch comparesketch,$(MAKECMDGOALS))
bin/%: src/%.cpp $(wildcard include/*.hpp) $(wildcard vendor/*) | $(BUILT_BY_GOALS)
	$(if $(filter all $*,$(BUILT_BY_GOALS)),,$(MAKE) bin_dir $*)

treerulestest: bin/uniqsketch bin/querysketch bin/comparesketch
	python3 test/tree_rules/run_tree_rules.py bin test/tree_rules_work

# Suites are chained with && so the first failing one fails the target; joined
# with ';' (as before) a failed assertion left `make test` exiting 0.
test: uniqsketchtest querysketchtest bloomfiltertest comparesketchtest treesketchtest headerstest e2etest treerulestest
	cd test && ./uniqsketchtest > /dev/null && ./querysketchtest > /dev/null && ./bloomfiltertest > /dev/null && ./comparesketchtest > /dev/null && ./treesketchtest > /dev/null && ./headerstest > /dev/null && ./e2etest > /dev/null

# The tools are file targets here as well: `make install` builds what is missing
# or older than a source and copies the three, so `make` followed by
# `make install` (which may run as another user) compiles once.
# DESTDIR and PREFIX are quoted in the recipe, so that they may hold a space, and
# inside quotes the shell expands no ~. zsh and a POSIX sh hand PREFIX=~/dir over
# as it is typed (bash expands it first), which put the tools into a directory
# named "~" under the source tree: so a leading ~ or ~/ of either is replaced by
# $(HOME) here. A tilde that is left (~name, or no HOME) stops the install.
expand_tilde = $(if $(and $(HOME),$(filter ~ ~/%,$(firstword $(1)))),$(patsubst ~%,$(HOME)%,$(1)),$(1))
INSTALLBIN = $(call expand_tilde,$(DESTDIR))$(call expand_tilde,$(PREFIX))/bin
TILDE_LEFT = $(filter ~%,$(firstword $(call expand_tilde,$(DESTDIR))) $(firstword $(call expand_tilde,$(PREFIX))))
install: bin/uniqsketch bin/querysketch bin/comparesketch
	$(if $(TILDE_LEFT),$(error $(TILDE_LEFT): only a leading ~ or ~/ of DESTDIR and PREFIX is expanded, and only when HOME is set; give the directory in full))
	install -d "$(INSTALLBIN)"
	install -m 755 bin/uniqsketch bin/querysketch bin/comparesketch "$(INSTALLBIN)"

clean:
	rm -f bin/uniqsketch bin/querysketch bin/comparesketch

# What `make test` leaves under test/: the entries of .gitignore.
test_clean:
	cd test && rm -f uniqsketchtest querysketchtest bloomfiltertest comparesketchtest \
		treesketchtest headerstest e2etest db_uniq_count.tsv \
		ref_test_1.cand expected_ref_test_1.cand ref_test_2.cand expected_ref_test_2.cand \
		out_querysketch*.tsv log_out_querysketch*.tsv logread_out_querysketch*.tsv \
		test_out_uniqsketch.txt tree_A.fa tree_B.fa tree_C.fa tree_out.tsv \
		tree_test_index.tsv cmp_*
	rm -rf test/e2e_work test/tree_rules_work

.PHONY: all bin_dir uniqsketch querysketch comparesketch install clean test_clean \
	test treerulestest uniqsketchtest querysketchtest bloomfiltertest \
	comparesketchtest treesketchtest headerstest e2etest
