CFLAGS = -O3 -march=native
OBJS = aes256ctr.o gaussian_avx.o lanes.o lanes_mp.o lanes_rq.o lanes_sampler.o

liblanes.a: $(OBJS)
	ar ru $@ $^
	ranlib $@

%.o : %.c
	gcc $(CFLAGS) -o $@ -c $< 

aes256ctr.o: aes256ctr.h
gaussian_avx.o: gaussian_avx.h
lanes.o: lanes.h aes256ctr.h lanes_mp.h lanes_sampler.h gaussian_avx.h lanes_mod.h lanes_rq.h
lanes_mp.o: lanes_mp.h lanes_rq.h aes256ctr.h lanes_sampler.h lanes_mod.h
lanes_rq.o: lanes_rq.h lanes_mod.h
lanes_sampler.o: lanes_sampler.h lanes_rq.h aes256ctr.h lanes_mod.h

all: liblanes.a

.PHONY: clean
clean:
	rm -f liblanes.a *.o
