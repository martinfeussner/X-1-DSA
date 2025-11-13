#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#include "parameters.h"
#include "rng.h"
#include "rng_functions.h"
#include "common_functions.h"

/**
 * Computes the inverse of an n×n matrix A over GF(256). Returns false if A is singular.
 *
 * @param n      Dimension of the square matrix.
 * @param A      Input matrix to be inverted.
 * @param A_inv  Output matrix to store the inverse of A.
 * @return       true if inversion is successful; false if A is singular.
 */
bool matrix_inverse(int n, unsigned char** A, unsigned char** A_inv)
{
	unsigned char** B = allocate_matrix(n, n);
    copy_matrix(n, n, A, B);
    
    zero_matrix(n, n, A_inv);
    for(int i=0; i<n; i++)
    	A_inv[i][i] = 1;
    
    for(int col=0; col<n; col++)
    {
        int pivot_row = -1;

        for(int row=col; row<n; row++)
        {
            if(B[row][col]!=0)
            {
                pivot_row = row;
                break;
            }
        }

        if(pivot_row==-1)
        {
        	zero_matrix(n, n, A_inv);
        	free_matrix(n, B); B = NULL;
        	return false;
		}
    
        if(pivot_row!=col)
        {
            for(int j=0; j<n; j++)
            {
                unsigned char t = B[col][j];
                B[col][j] = B[pivot_row][j];
                B[pivot_row][j] = t;
                
                t = A_inv[col][j];
                A_inv[col][j] = A_inv[pivot_row][j];
                A_inv[pivot_row][j] = t;   
            }
        }

        unsigned char pivot = B[col][col];
        unsigned char pivot_inv = inverse(pivot);

        for(int j=col; j<n; j++)
            B[col][j] = mult(pivot_inv, B[col][j]);
        
        for(int j=0; j<n; j++)
            A_inv[col][j] = mult(pivot_inv, A_inv[col][j]);

        for(int row=0; row<n; row++)
        {
            if(row!=col && B[row][col] != 0)
            {
                unsigned char factor = B[row][col];
                
                for(int j=col; j<n; j++)
                    B[row][j] = (B[row][j] ^ mult(factor, B[col][j]));
                
                for(int j=0; j<n; j++)
                    A_inv[row][j] = (A_inv[row][j] ^ mult(factor, A_inv[col][j]));
            }
        }
    }
    
    free_matrix(n, B); B = NULL;
    
    return true;
}

/**
 * Checks whether an n×n matrix A over GF(256) is invertible.
 *
 * @param n  Dimension of the square matrix.
 * @param A  Input matrix to test.
 * @return   true if A is invertible; false otherwise.
 */
bool is_matrix_invertible(int n, unsigned char** A)
{
    unsigned char** B = allocate_matrix(n, n);
    copy_matrix(n, n, A, B);

    for(int col=0; col<n; col++)
    {
        int pivot_row = -1;

        for(int row=col; row<n; row++)
        {
            if(B[row][col]!=0)
            {
                pivot_row = row;
                break;
            }
        }

        if(pivot_row==-1)
        {
        	free_matrix(n, B); B = NULL;
        	return false; 
		}
    
        if(pivot_row!=col)
        {
            for(int j=0; j<n; j++)
            {
                unsigned char t = B[col][j];
                B[col][j] = B[pivot_row][j];
                B[pivot_row][j] = t;
            }
        }

        unsigned char pivot = B[col][col];
        unsigned char pivot_inv = inverse(pivot);

        for(int row=col+1; row<n; row++)
        {
            if(B[row][col]!=0)
            {
                unsigned char factor = mult(pivot_inv, B[row][col]);
                
                for(int j=col; j<n; j++)
                    B[row][j] = (B[row][j] ^ mult(factor, B[col][j]));
            }
        }
    }
	
	free_matrix(n, B); B = NULL;
	
	return true; 
}


/** Generates a key pair for X-1.
 *  Randomly samples invertible matrices S1, S2, and T, constructs the
 *  public key as described in the text.
 *  Returns 0 on success.
 */
int key_gen(unsigned char* pk, unsigned char* sk)
{
	unsigned char** S1 = allocate_matrix(N, N);
	unsigned char** S1_inv = allocate_matrix(N, N);
	unsigned char** T = allocate_matrix(M, K);
	unsigned char** T1_inv = allocate_matrix(M, M);
	
	while(true)
	{
		randombytes(sk, 48);
    	initialize_rng(sk, 48);

		for(int i=0; i<N; i++)
			for(int j=0; j<N; j++)
				S1_inv[i][j] = rng_byte();
		
		for(int i=0; i<M; i++)
			for(int j=0; j<M; j++)
				T1_inv[i][j] = rng_byte();
			
		if(matrix_inverse(N, S1_inv, S1) && matrix_inverse(M, T1_inv, T))
			break;
	}
	
	free_matrix(N, S1_inv); S1_inv = NULL;
	free_matrix(M, T1_inv); T1_inv = NULL;
	
	for(int i=0; i<M; i++)
		for(int j=M; j<K; j++)
			T[i][j] = rng_byte();
	
	clear_rng();

	unsigned char*** FS = allocate_stacked_matrix(K, N, N);
	unsigned char*** P = allocate_stacked_matrix(M, N, N);
	
	for(int i1=0; i1<N; i1++)
		for(int i2=0; i2<N; i2++)
			for(int j1=0; j1<N; j1++)
				for(int j2=0; j2<N; j2++)
					FS[i1+i2][j1][j2] ^= mult(S1[i1][j1], S1[i2][j2]);
	
	for(int i=0; i<M; i++)
		for(int j=0; j<K; j++)
			for(int i1=0; i1<N; i1++)
				for(int j1=0; j1<N; j1++)
					P[i][i1][j1] ^= mult(T[i][j], FS[j][i1][j1]);
	
	free_matrix(N, S1); S1 = NULL;
	free_matrix(M, T); T = NULL;
	free_stacked_matrix(K, N, FS); FS = NULL;
	
	int idx = 0;
	for(int i=0; i<M; i++)
		for(int i1=0; i1<N; i1++)
			for(int j1=i1; j1<N; j1++)
				pk[idx++] = P[i][i1][j1];
	
	free_stacked_matrix(M, N, P); P = NULL;

    return 0;
}


