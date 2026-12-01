CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: filter

filter: src/filter.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: filter
	./filter

clean:
	rm -f filter
