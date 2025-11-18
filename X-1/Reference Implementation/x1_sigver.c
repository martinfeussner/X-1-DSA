#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#include "parameters.h"
#include "common_functions.h"
#include "keccak.h"

/** Checks if vector a is in canonical form, i.e., its first nonzero element equals 1. */
bool is_canonical_form(unsigned char* a)
{
	for(int i=0; i<N; i++)
		if(a[i]!=0)
			return (a[i]==1);

	return false;
}

/** Checks if the augmented matrix A (size m×(n+1)) represents a consistent linear system over GF(256) and returns its solution in sol. */
bool solution_to_system(int m, int n, unsigned char** A, unsigned char* sol)
{
	for(int col=0; col<n; col++)
	{
		int pivot_row = -1;

		for(int row=col; row<m; row++)
		{
			if(A[row][col]!=0)
			{
				pivot_row = row;
				break;
			}
		}

		if(pivot_row==-1)
		{
			return false;
		}

		if(pivot_row!=col)
		{
			for(int j=col; j<n+1; j++)
			{
				unsigned char t = A[col][j];
				A[col][j] = A[pivot_row][j];
				A[pivot_row][j] = t;
			}
		}

		unsigned char pivot = A[col][col];
		unsigned char pivot_inv = inverse(pivot);

        for(int j=col; j<n+1; j++)
            A[col][j] = mult(pivot_inv, A[col][j]);

		for(int row=0; row<m; row++)
		{
			if(row!=col && A[row][col]!=0)
            {
                unsigned char factor = A[row][col];
                
                for(int j=col; j<n+1; j++)
                    A[row][j] ^= mult(factor, A[col][j]);
            }	
		}
	}

	// sweep for inconsistency in remaining rows
	for(int i=n; i<m; i++)
		if(A[i][n]!=0)
			return false;
	
	for(int i=0; i<n; i++)
		sol[i] = A[i][n];
	
	return true;
}

/** Verifies an X-1 digital signature sm using public key pk.
 *  Extracts w2 (the signature) and message m, computes h = SHAKE256(m),
 *  reconstructs the system matrix from pk, and checks if there exists a solution w1 such that w1*A*w2 = h.
 *  Returns 0 if valid; 1 if verification fails.
 */
int sig_ver(unsigned char *m, unsigned long long *mlen, const unsigned char *sm, unsigned long long smlen, const unsigned char *pk)
{
	unsigned char u[N];
	for(int i=0; i<N; i++)	
		u[i] = sm[i];

	if(!is_canonical_form(u))
		return 1; // Verification Unsuccessfull

	*mlen = smlen-N;
	for(int i=0; i<*mlen; i++)
		m[i] = sm[N+i];
	
	unsigned char h[M];
	FIPS202_SHAKE256(m, *mlen, h, M);
	
	unsigned char** system_matrix = allocate_matrix(M, N+1);
	unsigned char** Ai = allocate_matrix(N, N);
	int index = 0;
	
	for(int i=0; i<M; i++)
	{
		for(int i1=0; i1<N; i1++)
		{
			for(int j1=i1; j1<N; j1++)
			{
				Ai[i1][j1] = pk[index++];
				Ai[j1][i1] = Ai[i1][j1];
			}	
		}
		
		mv_multiply(N, N, Ai, u, system_matrix[i]);
		system_matrix[i][N] = h[i];
	}
	
	unsigned char v[N];
	bool system_consistent = solution_to_system(M, N, system_matrix, v);
	
	free_matrix(M, system_matrix); system_matrix = NULL;
	free_matrix(N, Ai); Ai = NULL;
	
	if(system_consistent)
	{
		if(is_canonical_form(v))
		{
			if(which_is_smaller(u, v)==0)
			{
				return 0; // Verification Successfull
			}
		}
	}
	
	return 1; // Verification Unsuccessfull
}

