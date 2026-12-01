CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: integrator

integrator: src/integrator.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: integrator
	./integrator

clean:
	rm -f integrator
