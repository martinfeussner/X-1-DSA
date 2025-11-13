#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#include "parameters.h"
#include "keccak.h"
#include "rng_functions.h"
#include "common_functions.h"

/** Computes x^256 mod f(x) over GF(256) and stores the result in x256. */
void compute_x256modf(unsigned char* x256, int deg_f, unsigned char* f)
{
	int deg_x = Q;
	
	unsigned char r[deg_x+1];
	zero_vector(deg_x, r);
	r[deg_x] = 1;
	
	for(int i=deg_x-deg_f; i>=0; i--)
	{
		unsigned char t = r[deg_f+i];
		for(int j=0; j<=deg_f; j++)
			r[i+j] ^= mult(t, f[j]);
	}
	
	copy_vector(deg_f+1, r, x256);
}

/** Computes (x256 * h) mod f(x) over GF(256) and stores the result in result. */
void product_modf(unsigned char* x256, unsigned char* h, int deg_f, unsigned char* f, unsigned char* result)
{
	// computes x256*h % f where h is some power of x256 % f
	int deg_x = 2*deg_f;
	
	unsigned char r[deg_x+1];
	zero_vector(deg_x+1, r);
	
	for(int i=0; i<deg_f; i++)
		for(int j=0; j<deg_f; j++)
			r[i+j] ^= mult(x256[i], h[j]);
	
	for(int i=deg_x-deg_f; i>=0; i--)
	{
		unsigned char t = r[deg_f+i];
		for(int j=0; j<=deg_f; j++)
			r[i+j] ^= mult(t, f[j]);
	}
	
	copy_vector(deg_f+1, r, result);
}

/** Multiplies two polynomials f1 and f2 over GF(256) and stores the result in f. */
void poly_mult(int deg_f1, unsigned char* f1, int deg_f2, unsigned char* f2, unsigned char* f)
{
	zero_vector(deg_f1+deg_f2+1, f);

	for(int i=0; i<=deg_f1; i++)
		for(int j=0; j<=deg_f2; j++)
			f[i+j] ^= mult(f1[i], f2[j]);
}

/** Computes the GCD of f and g over GF(256); stores normalized gcd and returns its degree. */
int poly_gcd(int deg_f, unsigned char* f, int deg_g, unsigned char* g, unsigned char* gcd)
{
	unsigned char temp_n[deg_f+1];
    unsigned char temp_d[deg_f+1];
    unsigned char q[deg_f+1];
    unsigned char r[deg_f+1];
    
    copy_vector(deg_f+1, f, temp_n);
    copy_vector(deg_g+1, g, temp_d);
	int deg_n = deg_f;
	int deg_d = deg_g;

    while(deg_d>=0)
    {
    	copy_vector(deg_n+1, temp_n, r);
    	zero_vector(deg_n-deg_d+1, q);

        for(int i=deg_n-deg_d; i>=0; i--)
        {
            if(r[deg_d+i]!=0)
            {
                unsigned char coef = mult(r[deg_d+i], inverse(temp_d[deg_d]));
                q[i] = coef;

                for(int j=0; j<=deg_d; j++)
                    r[i+j] ^= mult(coef, temp_d[j]);
            }
        }

        int new_deg_d = -1;
        for(int i=deg_d-1; i>=0; i--)
        {
            if(r[i]!=0)
            {
                new_deg_d = i;
                break;
            }
        }
		
		copy_vector(deg_d+1, temp_d, temp_n);
		copy_vector(deg_d+1, r, temp_d);
        deg_n = deg_d;
        deg_d = new_deg_d;
    }
    
    zero_vector(deg_f+1, gcd);

    unsigned char inv = inverse(temp_n[deg_n]);
    for(int i=0; i<=deg_n; i++)
        gcd[i] = mult(inv, temp_n[i]);
	
    return deg_n;
}

/** Divides f by g over GF(256) and stores the quotient in result. */
void poly_divide_factor(int deg_f, unsigned char* f, int deg_g, unsigned char* g, unsigned char* result)
{
    unsigned char temp[deg_f+1];
    copy_vector(deg_f+1, f, temp);

    int deg_result = deg_f - deg_g;
    zero_vector(deg_result+1, result);

    for(int i=deg_result; i>=0; i--)
    {
    	unsigned char coef = temp[deg_g+i];
    	
        if(coef!=0)
        {
            coef = mult(coef, inverse(g[deg_g]));
            result[i] = coef;

            for(int j=0; j<=deg_g; j++)
                temp[i+j] ^= mult(coef, g[j]);
        }
    }
}

/** Checks if (x + c) is a factor of f(x) by evaluating f(c) == 0. */
bool is_linear_factor(unsigned char c, int deg_f, unsigned char* f)
{
	unsigned char evaluation = f[0];
	
	for(int i=1; i<=deg_f; i++)
		evaluation ^= mult(f[i], power(c, i));
	
	return (evaluation == 0);
}

/** Finds a subset of given degrees whose sum equals N-1; returns the bitmask of that subset or 0 if none found. */
int check_combinations(int n, unsigned char* degrees)
{
	int target_degree = N-1;	
	int total = 1 << n;

	for(int mask=1; mask<total; mask++)
	{
		int sum = 0;

		for(int i=0; i<n; i++)
			if(mask & (1 << i))
				sum += degrees[i];

		if(sum==target_degree)
			return mask;
	}
	
	return 0;
}

/** Updates the factor list with a new factor, divides f by it, and checks if collected factors reach degree N-1. */
int update_factors_list_and_f(int deg_factor, unsigned char* factor, int* deg_f, unsigned char* f, int* num_factors, unsigned char* degrees, unsigned char** factors_list)
{
	degrees[*num_factors] = deg_factor;
	copy_vector(deg_factor+1, factor, factors_list[*num_factors]);
	int new_deg_f = *deg_f - deg_factor;

	if(new_deg_f==0)
	{
		f[0] = 1;
		
		*num_factors += 1;
		*deg_f = new_deg_f;
		
		return check_combinations(*num_factors, degrees);
	}
	else
	{
		unsigned char t[new_deg_f+1];
		poly_divide_factor(*deg_f, f, deg_factor, factor, t);
		copy_vector(new_deg_f+1, t, f);
		
		*num_factors += 1;
		*deg_f = new_deg_f;
		
		return check_combinations(*num_factors, degrees);
	}
}

/** Builds the Berlekamp matrix B for polynomial f over GF(256). */
void build_berlekamp_matrix(int deg_f, unsigned char* f, unsigned char** B)
{
	zero_matrix(deg_f, deg_f, B);
	B[0][0] = 1; // x^256*0
	
	unsigned char x256[deg_f];
	compute_x256modf(x256, deg_f, f);
	
	copy_vector(deg_f, x256, B[1]); // x^256*1

	for(int i=2; i<deg_f; i++) // x^256*2 ... // x^256*n
		product_modf(x256, B[i-1], deg_f, f, B[i]);
		
	for(int i=0; i<deg_f; i++)
		B[i][i] ^= 1;
	
	for(int i=0; i<deg_f; i++) //transpose
	{
		for(int j=i+1; j<deg_f; j++)
		{
			unsigned char t = B[i][j];
			B[i][j] = B[j][i];
			B[j][i] = t;
		}
	}
}

/** Generates a random nonzero null-space vector v of B given its rank and column order. */
int get_random_null_vector(unsigned char** B, unsigned char* v, unsigned char* solution_order, int rank, int n)
{
	unsigned char t[n];
	int deg_v = 0;
	
	while(deg_v==0)
	{
		zero_vector(n, t);
		
		for(int i=rank; i<n; i++)
			t[i] = rng_byte();
		
		for(int i=0; i<rank; i++)
			for(int j=rank; j<n; j++)
				t[i] ^= mult(t[j], B[i][j]);
	
		for(int i=0; i<n; i++)
			v[solution_order[i]] = t[i];
			
		for(int i=0; i<n; i++)
			if(v[i]!=0)
				deg_v = i;
	}
	
	return deg_v;
}

/** Compute the null space of matrix B (n×n) over GF(256); returns nullity (n - rank) */
int null_space(int n, unsigned char** B, unsigned char* solution_order)
{
	for(int i=0; i<n; i++)
		solution_order[i] = i;
	
    for(int rank=0; rank<n; rank++)
    {
        int pivot_row = -1;
        int pivot_col = -1;
        bool pivot_found = false;

        for(int col=rank; col<n; col++)
        {
        	for(int row=rank; row<n; row++)
	        {
	            if(B[row][col] != 0)
	            {
	                pivot_row = row;
	                pivot_col = col;
	                pivot_found = true;
	                break;
	            }
	        }
	        
	        if(pivot_found)
                break;
		}

        if(!pivot_found)
        {
        	return n-rank;
		}
    
        if(pivot_row!=rank)
        {
            for(int j=0; j<n; j++)
            {
                unsigned char t = B[rank][j];
                B[rank][j] = B[pivot_row][j];
                B[pivot_row][j] = t;
            }
        }
        
        if(pivot_col!=rank)
        {
            for(int i=0; i<n; i++)
            {
                unsigned char t = B[i][rank];
                B[i][rank] = B[i][pivot_col];
                B[i][pivot_col] = t;
            }
            
            int t = solution_order[rank];
            solution_order[rank] = pivot_col;
            solution_order[pivot_col] = t;
        }

        unsigned char pivot = B[rank][rank];
        unsigned char pivot_inv = inverse(pivot);

        for(int j=rank; j<n; j++)
            B[rank][j] = mult(pivot_inv, B[rank][j]);

        for(int row=0; row<n; row++)
        {
            if(row!=rank && B[row][rank] != 0)
            {
                unsigned char factor = B[row][rank];
                
                for(int col=rank; col<n; col++)
                {
                    B[row][col] = (B[row][col] ^ mult(factor, B[rank][col]));
                }
            }
        }
    }
    
    return 0;
}

/** Constructs desired f1,f2 by multiplying selected factors (based on mask) from factors_list. */
void construct_f1_f2(unsigned char* f, unsigned char* f1, unsigned char* f2, int mask, int num_factors, unsigned char* degrees, unsigned char** factors_list)
{
	unsigned char t[N];
	int deg_f = K-1;
	int deg_f1 = 0;
	zero_vector(N, f1);
	zero_vector(N, f2);
	f1[0] = 1;
	
	for(int i=0; i<num_factors; i++)
	{
		if(mask&(1<<i))
		{
			copy_vector(deg_f1+1, f1, t);
			poly_mult(deg_f1, t, degrees[i], factors_list[i], f1);
			deg_f1 += degrees[i];
		}
	}
	
	poly_divide_factor(deg_f, f, deg_f1, f1, f2);
}

/** Factors a polynomial over GF(256) using linear and Berlekamp methods; stores the found nontrivial factors f1,f2 and returns true if such a factorization exists, false otherwise. */
bool factorisation(unsigned char* original_f, unsigned char* f1, unsigned char* f2)
{
	unsigned char** factors_list = allocate_matrix(K, K);
	unsigned char degrees[K];
	int num_factors = 0;
	int mask = 0;
	
	unsigned char f[K];
	copy_vector(K, original_f, f);
	int deg_f = K-1;
	
	unsigned char linear_factor[K];
	int linear_deg = 1;
	zero_vector(K, linear_factor);
	linear_factor[1] = 1;
	
	unsigned char** B = allocate_matrix(K, K); // Berlekamp matrix
	unsigned char solution_order[K];
	unsigned char v[K];
	unsigned char g[K];
	
	// Linear Factors
	for(int c=0; c<Q; c++)
	{
		if(is_linear_factor(c, deg_f, f))
		{
			linear_factor[0] = c;
			mask = update_factors_list_and_f(linear_deg, linear_factor, &deg_f, f, &num_factors, degrees, factors_list);
			c -= 1;
	
			if(mask!=0)
			{
				construct_f1_f2(original_f, f1, f2, mask, num_factors, degrees, factors_list);
				goto return_block;
			}
		}
	}
	
	// Berlekamp Approach
	while(true)
	{
		build_berlekamp_matrix(deg_f, f, B);
		
		int nullity = null_space(deg_f, B, solution_order);
		int rank = deg_f - nullity;
			
		if(nullity==1)
			goto return_block;

		while(true)
		{
			int deg_v = get_random_null_vector(B, v, solution_order, rank, deg_f);
			
			for(int c=0; c<Q; c++)
			{
				v[0] = c;

				int deg_g = poly_gcd(deg_f, f, deg_v, v, g);
				
				if(deg_g>0 && deg_g<deg_f)
				{
					mask = update_factors_list_and_f(deg_g, g, &deg_f, f, &num_factors, degrees, factors_list);

					if(mask!=0)
					{
						construct_f1_f2(original_f, f1, f2, mask, num_factors, degrees, factors_list);	
						goto return_block;

					}
					
					 goto outer_continue;
				}	
			}
		}
		
		outer_continue:;
	}
	
	return_block:		
		free_matrix(K, factors_list); factors_list = NULL;
		free_matrix(K, B); B = NULL;
		return mask != 0;
}


 /** Scales a polynomial so its first nonzero coefficient is 1 (canonical form). */
bool canonical_form(unsigned char* a)
{
	int fnz_index = -1;
	
	for(int i=0; i<N; i++)
	{
		if(a[i]!=0)
		{
			fnz_index = i;
			break;
		}
	}
	
	if(fnz_index==-1)
		return false;
	
	unsigned char fnz_inverse = inverse(a[fnz_index]);
	
	for(int i=fnz_index; i<N; i++)
		a[i] = mult(fnz_inverse, a[i]);
	
	return true;
}


 /** Sets the signature (uov) given u,v to meet the description */
bool set_signature(unsigned char* u, unsigned char* v, unsigned char* uov)
{
	if(canonical_form(u) && canonical_form(v))
	{
		bool choice = which_is_smaller(u, v);	
		
		if(choice==0)
		{
			copy_vector(N, u, uov);
		}
		else
		{
			copy_vector(N, v, uov);
		}
			
		return true;
	}
	else
	{
		return false;
	}
}


/** Generates a X-1 digital signature for message m using secret key sk.
 *  Constructs a random polynomial f from y satisfying Ty = h, attempts to factor it to obtain f2,
 *  and sets the signature as the canonical form of w2 = S2_inv * f2.
 *  Returns 0 on success; repeats until a valid signature is found.
 */
int sig_gen(unsigned char* sm, unsigned long long* smlen, const unsigned char * m, unsigned long long mlen, const unsigned char *sk)
{
	initialize_rng((unsigned char*)sk, 48);
	
	unsigned char** S1_inv = allocate_matrix(N, N);
	unsigned char** T1_inv = allocate_matrix(M, M);
	unsigned char** T2 = allocate_matrix(M, K-M);

	for(int i=0; i<N; i++)
		for(int j=0; j<N; j++)
			S1_inv[i][j] = rng_byte();
	
	for(int i=0; i<M; i++)
		for(int j=0; j<M; j++)
			T1_inv[i][j] = rng_byte();
	
	for(int i=0; i<M; i++)
		for(int j=0; j<K-M; j++)
			T2[i][j] = rng_byte();
	
	clear_rng();
	
	unsigned char h[M];
	FIPS202_SHAKE256(m, mlen, h, M);

	//.....................................//
	unsigned char new_seed[48];
	FIPS202_SHAKE256(m, mlen, new_seed, 48);
	for(int i=0; i<48; i++)
		new_seed[i] += sk[i];
	initialize_rng(new_seed, 48);
	//.....................................//
	
	unsigned char f[K];
	unsigned char f1[N];
	unsigned char f2[N];
	unsigned char u[N];
	unsigned char v[N];
	unsigned char uov[N];

	while(true)
	{
		unsigned char y2[K-M];
		for(int i=0; i<K-M-1; i++)
			y2[i] = rng_byte();	
		y2[K-M-1] = rng_byte_nz();
		
		unsigned char z[M];
		mv_multiply(M, K-M, T2, y2, z);
		for(int i=0; i<M; i++)
			z[i] ^= h[i];
		
		unsigned char y1[M];
		mv_multiply(M, M, T1_inv, z, y1);

		unsigned char monic_scaling_factor = inverse(y2[K-M-1]);
		for(int i=0; i<M; i++)
			f[i] = mult(monic_scaling_factor, y1[i]);	
		for(int i=0; i<K-M; i++)
			f[M+i] = mult(monic_scaling_factor, y2[i]);

		if(factorisation(f, f1, f2))
		{
			mv_multiply(N, N, S1_inv, f1, u);
			mv_multiply(N, N, S1_inv, f2, v);
			
			if(set_signature(u, v, uov))
			{
				free_matrix(N, S1_inv); S1_inv = NULL;
				free_matrix(M, T1_inv); T1_inv = NULL;
				free_matrix(M, T2); T2 = NULL;
				
				*smlen = N + mlen;
				for(int i=0; i<N; i++)
					sm[i] = uov[i];
				for(int i=0; i<mlen; i++)
					sm[N+i] = m[i];
				
				return 0;
			}
		}	
	}
}

