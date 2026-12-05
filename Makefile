CFLAGS = -O3 -march=native
INC = -Ilav -Irounding -Ilanes_plus -Ilanes -Iprg
MODULES = prg lanes lanes_plus rounding lav
SUBLIB = lav/liblav.a rounding/librounding.a lanes_plus/liblanes_plus.a lanes/liblanes.a prg/libprg.a
OBJS = test.o rng.o cpucycles.o 

all: modules test

modules:
	for dir in $(MODULES); do \
		$(MAKE) -C $$dir; \
	done

test: $(OBJS) modules
	gcc $(CFLAGS) $(INC) -o $@ $(OBJS) $(SUBLIB)

KAT_FLAGS = -mavx2 -mfma -maes
ifeq ($(shell uname -s),Darwin)
# The reference uses x86 intrinsics, including on Apple Silicon under Rosetta.
KAT_FLAGS += -arch x86_64
endif
ifneq (,$(findstring clang,$(shell $(CC) --version)))
KAT_FLAGS += -D_mm_cvtsi64x_si128=_mm_cvtsi64_si128 \
             -Wno-error=incompatible-function-pointer-types
endif
kat: kat.c $(wildcard $(addsuffix /*.[ch],$(MODULES)))
	$(CC) $(filter-out -march=native,$(CFLAGS)) $(KAT_FLAGS) $(INC) -o $@ $(filter %.c,$^)

%.o : %.c
	gcc $(CFLAGS) $(INC) -o $@ -c $<

rng.o: rng.h
cpucycles.o: cpucycles.h
test.o: rng.h cpucycles.h

.PHONY: clean
clean:
	rm -f *.o test kat
	for dir in $(MODULES); do \
		$(MAKE) -C $$dir clean; \
	done
