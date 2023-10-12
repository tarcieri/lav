CFLAGS = -O3 -march=native
OBJS = lanes_plus.o lanes_plus_rq.o
INC = -I../lanes -I../prg

liblanes_plus.a: $(OBJS)
	ar ru $@ $^
	ranlib $@

%.o : %.c
	gcc $(CFLAGS) $(INC) -o $@ -c $<

lanes_plus.o: lanes_plus.h lanes_plus_rq.h lanes_plus_mod.h
lanes_plus_rq.o: lanes_plus_rq.h lanes_plus_mod.h

all: liblanes_plus.a

.PHONY: clean
clean:
	rm -f liblanes_plus.a *.o
