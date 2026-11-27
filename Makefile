#   bwtk: bigWig Toolkit
#   Copyright (C) 2025  Benjamin Jean-Marie Tremblay
#
#   This program is free software: you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation, either version 3 of the License, or
#   (at your option) any later version.
#
#   This program is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#   GNU General Public License for more details.
#
#   You should have received a copy of the GNU General Public License
#   along with this program.  If not, see <https://www.gnu.org/licenses/>.

CC ?=cc
CFLAGS +=-std=gnu99
LDLIBS +=-lm
PREFIX  ?=/usr/local
BINDIR  ?=bin
DESTDIR ?=

# Warnings only apply to bwtk itself, not the vendored libraries.
WARNINGS ?=-Wall -Wextra -Wno-sign-compare -Wno-unused-function
ifneq ($(WERROR),)
	WARNINGS+=-Werror
endif

ZLIBDIR ?=libs/zlib
ZLIB :=$(ZLIBDIR)/libz.a

LIBBWDIR ?=libs/libBigWig
LIBBW :=$(LIBBWDIR)/libBigWig.a

# The bundled libBigWig compresses and decompresses blocks with libdeflate (only the zlib-format files are built).
LIBDEFLATEDIR ?=libs/libdeflate
LIBDEFLATE :=$(LIBDEFLATEDIR)/libdeflate.a
LIBDEFLATE_OBJS :=$(addprefix $(LIBDEFLATEDIR)/lib/,deflate_decompress.o zlib_decompress.o deflate_compress.o zlib_compress.o adler32.o utils.o arm/cpu_features.o x86/cpu_features.o)

ifeq ($(bw_dyn),)
	CFLAGS+=-DNOCURL
	LDLIBS+=$(LIBBW) $(LIBDEFLATE)
else
	LDLIBS+=-lBigWig
endif

ifeq ($(z_dyn),)
	LDLIBS+=$(ZLIB)
else
	LDLIBS+=-lz
endif

# Bundled static libraries are built on demand (zlib first).
STATIC_LIBS :=$(if $(z_dyn),,$(ZLIB)) $(if $(bw_dyn),,$(LIBDEFLATE) $(LIBBW))

# Build mode comes from the command line goals, so flags are known before make checks timestamps.
ifneq ($(filter debug,$(MAKECMDGOALS)),)
	CFLAGS+=-g3 -Og -Wdouble-promotion -fsanitize=address,undefined -fno-omit-frame-pointer
	LDFLAGS+=-g3 -Og -fsanitize=address,undefined
else
	CFLAGS+=-O3
	LDFLAGS+=-O3
endif

release: bwtk

debug: bwtk

$(ZLIB):
	(cd $(ZLIBDIR) && ./configure --prefix=./ --static)
	$(MAKE) -C $(ZLIBDIR)

libz: $(ZLIB)

# Rebuild when the vendored sources change, so a stale library is never linked.
$(LIBBW): $(wildcard $(LIBBWDIR)/*.c $(LIBBWDIR)/*.h) $(LIBDEFLATEDIR)/libdeflate.h
	$(MAKE) -C $(LIBBWDIR) lib-static INCLUDES="-I../libdeflate -DBW_USE_LIBDEFLATE"

libBigWig: $(LIBBW)

$(LIBDEFLATEDIR)/lib/%.o: $(LIBDEFLATEDIR)/lib/%.c $(wildcard $(LIBDEFLATEDIR)/*.h $(LIBDEFLATEDIR)/lib/*.h $(LIBDEFLATEDIR)/lib/*/*.h)
	$(CC) -O2 -I$(LIBDEFLATEDIR) -c $< -o $@

$(LIBDEFLATE): $(LIBDEFLATE_OBJS)
	-@rm -f $@
	$(AR) rcs $@ $(LIBDEFLATE_OBJS)

libdeflate: $(LIBDEFLATE)

# Delete the object when build flags change (at parse time, since make 3.81 caches 1-second mtimes).
objects :=src/bwtk.o
FLAGS_STAMP :=src/.build-flags
BUILD_FLAGS =$(CC) $(CFLAGS) $(WARNINGS) $(LDFLAGS) $(LDLIBS)
NON_BUILD_GOALS :=clean clean/bwtk test test-smoke install uninstall libz libBigWig libdeflate
ifneq ($(filter-out $(NON_BUILD_GOALS),$(or $(MAKECMDGOALS),release)),)
$(shell echo '$(BUILD_FLAGS)' | cmp -s - $(FLAGS_STAMP) || { echo '$(BUILD_FLAGS)' > $(FLAGS_STAMP); rm -f $(objects); })
endif

SOURCES :=src/bwtk.c $(wildcard src/*.h src/chromsizes/*.c src/libBigWig/*.h)

src/bwtk.o: $(SOURCES)
	$(CC) $(CFLAGS) $(WARNINGS) -c $< -o $@

clean/bwtk:
	-rm -f bwtk
	-rm -f src/*.o $(FLAGS_STAMP)

clean: clean/bwtk

bwtk: $(objects) $(STATIC_LIBS)
	$(CC) $(LDFLAGS) $(objects) -o $@ $(LDLIBS)

# Use whichever bwtk was built last, only building a release binary if there is none.
test:
	@test -x bwtk || $(MAKE) release
	cd test && bash test_suite.sh

test-smoke:
	@test -x bwtk || $(MAKE) release
	cd test && bash test.sh

install:
	@test -x bwtk || $(MAKE) release
	install -d $(DESTDIR)$(PREFIX)/$(BINDIR)
	install -p -m 755 ./bwtk $(DESTDIR)$(PREFIX)/$(BINDIR)

uninstall:
	-rm -f $(DESTDIR)$(PREFIX)/$(BINDIR)/bwtk

.PHONY: release debug libz libBigWig libdeflate clean clean/bwtk test test-smoke install uninstall
