CFLAGS = -O3 -march=native
OBJS = lav.o lav_sampler.o
INC = -Irounding -Ilanes_plus -Ilanes -Iprg
MODULES = prg lanes lanes_plus rounding
SUBLIB = liblav.a rounding/librounding.a lanes_plus/liblanes_plus.a lanes/liblanes.a prg/libprg.a

all: liblav.a modules test

liblav.a: $(OBJS)
	ar ru $@ $^
	ranlib $@

modules:
	for dir in $(MODULES); do \
		$(MAKE) -C $$dir; \
	done

test: test.o liblav.a modules
	gcc $(CFLAGS) $(INC) -o $@ test.o $(SUBLIB)

%.o : %.c
	gcc $(CFLAGS) $(INC) -o $@ -c $<

lav.o: lav.h lav_sampler.h
lav_sampler.o: lav_sampler.h
test.o: lav.h lav_sampler.h

.PHONY: clean
clean:
	rm -f liblav.a *.o test
	for dir in $(MODULES); do \
		$(MAKE) -C $$dir clean; \
	done
