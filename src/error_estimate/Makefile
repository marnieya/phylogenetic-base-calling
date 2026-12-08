# Build error_estimate: `make` here, or `make -C src/error_estimate` from the repo root.
CFLAGS ?= -O2
LDLIBS  = -lm

error_estimate: error_estimate.c
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

.PHONY: clean
clean:
	rm -f error_estimate
