CFLAGS = -O3 -march=native
OBJS = lanes.o lanes_mp.o lanes_rqhat.o lanes_sampler.o
INC = -I../prg

liblanes.a: $(OBJS)
	ar ru $@ $^
	ranlib $@

%.o : %.c
	gcc $(CFLAGS) $(INC) -o $@ -c $<

lanes.o: lanes.h lanes_mp.h lanes_sampler.h lanes_mod.h lanes_rqhat.h
lanes_mp.o: lanes_mp.h lanes_rqhat.h lanes_sampler.h lanes_mod.h
lanes_rqhat.o: lanes_rqhat.h lanes_mod.h
lanes_sampler.o: lanes_sampler.h lanes_rqhat.h lanes_mod.h

all: liblanes.a

.PHONY: clean
clean:
	rm -f liblanes.a *.o
