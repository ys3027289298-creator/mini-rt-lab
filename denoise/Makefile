CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: denoise

denoise: src/denoise.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: denoise
	./denoise

# Reproducibility proof: run the deterministic benchmark twice in separate
# processes, require byte-identical output, and archive the report.
repro: denoise
	./denoise > /tmp/denoise_run_1.txt
	./denoise > /tmp/denoise_run_2.txt
	cmp /tmp/denoise_run_1.txt /tmp/denoise_run_2.txt
	./denoise > $(CURDIR)/../artifacts/denoise_report.txt
	@echo "repro_ok: two runs byte-identical; report written to artifacts/denoise_report.txt"

clean:
	rm -f denoise

.PHONY: all test repro clean
