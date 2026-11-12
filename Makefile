CC = gcc-16
WARN = -Wall -Wextra -Wshadow -Wpedantic -Wformat=2 -Wstrict-prototypes \
	   -Wconversion -Wno-sign-conversion -fsanitize=address
CFLAGS = -std=c99 -O2 $(WARN) -fcx-limited-range 

PROGS = hmc mat_hmc qm_hmc
QM_OBJS = qm_hmc.o dynamics.o analysis.o fft.o rng.o

all: $(PROGS)

hmc: hmc.o
	$(CC) $(CFLAGS) $^ -o $@ 

mat_hmc: mat_hmc.o matrix.o
	$(CC) $(CFLAGS) $^ -o $@ 

qm_hmc: $(QM_OBJS)
	$(CC) $(CFLAGS) $^ -o $@ 

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f *.o $(PROGS)

-include $(wildcard *.d)

.PHONY: all clean
