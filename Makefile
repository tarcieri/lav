CFLAGS = -O3 -march=native
INC = -Ilav -Irounding -Ilanes_plus -Ilanes -Iprg
MODULES = prg lanes lanes_plus rounding lav
SUBLIB = lav/liblav.a rounding/librounding.a lanes_plus/liblanes_plus.a lanes/liblanes.a prg/libprg.a

all: modules test

modules:
	for dir in $(MODULES); do \
		$(MAKE) -C $$dir; \
	done

test: test.o modules
	gcc $(CFLAGS) $(INC) -o $@ test.o $(SUBLIB)

%.o : %.c
	gcc $(CFLAGS) $(INC) -o $@ -c $<

.PHONY: clean
clean:
	rm -f *.o test
	for dir in $(MODULES); do \
		$(MAKE) -C $$dir clean; \
	done
