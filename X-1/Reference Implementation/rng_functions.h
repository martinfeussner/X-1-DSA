#ifndef rng_functions_h
#define rng_functions_h

#include <stdbool.h>

void refill_rng_buffer(void);
unsigned char rng_byte(void);
unsigned char rng_byte_nz(void);
void initialize_rng(unsigned char* seed, int seed_size);
void clear_rng(void);

#endif
