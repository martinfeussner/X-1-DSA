#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include "rng.h"

// Defines the buffer size and buffer holding the random values for the RNG.
#define RNG_BUFFER_SIZE 5072 
unsigned char rng_buffer[RNG_BUFFER_SIZE];
int rng_buffer_idx = RNG_BUFFER_SIZE;  // Trigger refill on first use.

/**
 * This function refills the rng_buffer with random bytes.
 * It uses the 'randombytes' function to fill the buffer.
 */
void refill_rng_buffer()
{
    randombytes(rng_buffer, RNG_BUFFER_SIZE);
    rng_buffer_idx = 0;
}

/**
 * This function provides a random byte.
 * Bytes are fetched from the rng_buffer.
 *
 * @return A random byte.
 */
unsigned char rng_byte()
{
    if(rng_buffer_idx == RNG_BUFFER_SIZE)  // If buffer is empty, refill
    	refill_rng_buffer();
    	
    return rng_buffer[rng_buffer_idx++];
}

/**
 * This function provides a random non-zero byte.
 * Bytes are fetched from the rng_buffer.
 *
 * @return A random non-zero byte.
 */
unsigned char rng_byte_nz()
{
    unsigned char v;
    while (!(v = rng_byte()));
    return v;
}

/**
 * This function initializes the RNG with a given seed.
 * It also resets the buffer.
 *
 * @param seed        A pointer to the seed array.
 * @param seed_size   The size of the seed array.
 */
void initialize_rng(unsigned char* seed, int seed_size)
{
	randombytes_init(seed, NULL, seed_size);
    rng_buffer_idx = RNG_BUFFER_SIZE;
}

/**
 * This function zeros the rng_buffer
 */
void clear_rng()
{
	for(int i=0; i<RNG_BUFFER_SIZE; i++)
		rng_buffer[i] = 0;
}



