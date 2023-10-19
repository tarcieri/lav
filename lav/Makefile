CFLAGS = -O3 -march=native
OBJS = lav.o lav_sampler.o
INC = -I../rounding -I../lanes_plus -I../lanes -I../prg

liblav.a: $(OBJS)
	ar ru $@ $^
	ranlib $@

%.o : %.c
	gcc $(CFLAGS) $(INC) -o $@ -c $<

lav.o: lav.h lav_sampler.h
lav_sampler.o: lav_sampler.h

all: liblav.a

.PHONY: clean
clean:
	rm -f liblav.a *.o
