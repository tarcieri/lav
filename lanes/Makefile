CFLAGS = -O3 -march=native
OBJS = gaussian_avx.o lanes.o lanes_mp.o lanes_rq.o lanes_sampler.o
INC = -I../prg

liblanes.a: $(OBJS)
	ar ru $@ $^
	ranlib $@

%.o : %.c
	gcc $(CFLAGS) $(INC) -o $@ -c $<

gaussian_avx.o: gaussian_avx.h lanes_mod.h
lanes.o: lanes.h lanes_mp.h lanes_sampler.h gaussian_avx.h lanes_mod.h lanes_rq.h
lanes_mp.o: lanes_mp.h lanes_rq.h lanes_sampler.h lanes_mod.h
lanes_rq.o: lanes_rq.h lanes_mod.h
lanes_sampler.o: lanes_sampler.h lanes_rq.h lanes_mod.h

all: liblanes.a

.PHONY: clean
clean:
	rm -f liblanes.a *.o
