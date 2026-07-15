AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -I$(includedir) \
  -I$(OFFLINE_MAIN)/include  \
  -isystem`root-config --incdir`

lib_LTLIBRARIES = \
   libjerhistomaker.la

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(ROOTSYS)/lib

libjerhistomaker_la_LIBADD = \
  -lfun4all \
  -lphool \
  -lphparameter \
  -lglobalvertex \
  -lglobalvertex_io \
  -lffarawobjects \
  -ljetbase \
  -lcalo_io \
  -lcalotrigger \
  -lmbd_io

pkginclude_HEADERS = \
  JerHistoMaker.h

libjerhistomaker_la_SOURCES = \
  JerHistoMaker.cc

################################################
# linking tests
BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals_jerhistomaker

testexternals_jerhistomaker_SOURCES = testexternals.cc
testexternals_jerhistomaker_LDADD = libjerhistomaker.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f *Dict* $(BUILT_SOURCES) *.pcm
