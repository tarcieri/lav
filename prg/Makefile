CFLAGS = -O3 -march=native
OBJS = aes256ctr.o

libprg.a: $(OBJS)
	ar ru $@ $^
	ranlib $@

%.o : %.c
	gcc $(CFLAGS) -o $@ -c $<

aes256ctr.o: aes256ctr.h

all: libprg.a

.PHONY: clean
clean:
	rm -f libprg.a *.o
