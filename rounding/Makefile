CFLAGS = -O3 -march=native
OBJS = rounding.o
INC = -I../lanes_plus -I../lanes -I../prg

librounding.a: $(OBJS)
	ar ru $@ $^
	ranlib $@

%.o : %.c
	gcc $(CFLAGS) $(INC) -o $@ -c $<

rounding.o: rounding.h

all: librounding.a

.PHONY: clean
clean:
	rm -f librounding.a *.o
