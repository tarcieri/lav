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

%.o : %.c
	gcc $(CFLAGS) $(INC) -o $@ -c $<

rng.o: rng.h
cpucycles.o: cpucycles.h
test.o: rng.h cpucycles.h

.PHONY: clean
clean:
	rm -f *.o test
	for dir in $(MODULES); do \
		$(MAKE) -C $$dir clean; \
	done
