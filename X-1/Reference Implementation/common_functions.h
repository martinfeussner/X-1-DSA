#ifndef common_functions_h
#define common_functions_h

#include <stdbool.h>

unsigned char mult(unsigned char a, unsigned char b);
unsigned char power(unsigned char a, int b);
unsigned char inverse(unsigned char a);

unsigned char** allocate_matrix(int m, int n);
unsigned char*** allocate_stacked_matrix(int num, int m, int n);
void free_matrix(int n, unsigned char** A);
void free_stacked_matrix(int num, int m, unsigned char*** A_stacked);

void copy_vector(int n, unsigned char* a, unsigned char* a_copy);
void copy_matrix(int m, int n, unsigned char** A, unsigned char** A_copy);
void zero_vector(int n, unsigned char* a);
void zero_matrix(int m, int n, unsigned char** A);

void mv_multiply(int m, int n, unsigned char** A, unsigned char* b, unsigned char* c);
bool which_is_smaller(unsigned char* u, unsigned char* v);

#endif
