#include "normaldist.h"
#include "api.h"
#include "poly.h"
#include "randombytes.h"
#define _USE_MATH_DEFINES
#include <math.h>
//#include <x86intrin.h>
#ifdef _MSC_VER
#include <intrin.h>
#else
#include <x86intrin.h>
#endif
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>

typedef struct demc_args {
    int thread_num; // which thread this is
    unsigned int seed;  // seed for rand_r
    double (*current_chains)[ANTRAG_D / 2];
    double (*tmp_chains)[ANTRAG_D / 2];
    int d;
    double alpha;
} demc_args;

pthread_barrier_t barrier;

void write_array_to_file(int8_t f[ANTRAG_D], const char *filename) {
    FILE *file = fopen(filename, "a");
    if (file == NULL) {
        perror("Error opening file");
        return;
    }

    fprintf(file, "[");
    for (int i = 0; i < ANTRAG_D; i++) {
        fprintf(file, "%d", f[i]);
        if (i < ANTRAG_D - 1) {
            fprintf(file, ", ");
        }
    }
    fprintf(file, "]\n");

    fclose(file);
}

/**
 * Based on write_array_to_file, but for convergence tests.
 * 
 * author: Lauren Kaestle <lk2958@rit.edu>
 */
void write_coeffs_to_file(double x[ANTRAG_D/2], const char *filename) {
    FILE *file = fopen(filename, "a");
    if (file == NULL) {
        perror("Error opening file");
        return;
    }

    for (int i = 0; i < ANTRAG_D / 2; i++) {
        fprintf(file, "%f", x[i]);
        if (i < ANTRAG_D / 2 - 1) {
            fprintf(file, ", ");
        }
    }
    fprintf(file, "\n");

    fclose(file);
}

static void simple_frand(double *r, uint64_t *buf, size_t n) {
    // static const double pow2m64 = pow(2,-64);
    static const double pow2m64 = 5.42101086242752217e-20;
    randombytes((uint8_t*)buf, n*sizeof(uint64_t));
    for(size_t i=0; i<n; i++) {
	     r[i] = ((double)buf[i]) * pow2m64;
    }
}

/**
 * Function to generate a single random value
 * 
 * author: Lauren Kaestle <lk2958@rit.edu>
 */
double single_rng() {
    uint64_t rand_int = get64();
    double rand_double = (double)rand_int / (double)UINT64_MAX;
    return rand_double;
}

/**
 * Function for generating a single random value by generating an
 * array of them at a time, then accessing the next element of the
 * array
 * 
 * author: Lauren Kaestle <lk2958@rit.edu>
 */
double batch_rng(double *r, uint64_t *rint, int *idx, int batch_size) {
    *idx += 1;
    if ((*idx) >= batch_size)  {
        // generate another batch of random numbers
        simple_frand(r, rint, batch_size);
        // set idx back to 0 to get numbers from the new batch
        *idx = 0;
    }
    return r[*idx];
}

/* 
 * Decode a real vector as an integer vector with odd sum.
 *
 * In other words: solve CVP in the non trivial coset of the D_n lattice.
 *
 * This is done using the decoder described in Conway & Sloane 20.2:
 * round all coefficients to the nearest integer, and if the sum is even,
 * round the worst coefficient (the one farthest from Z) in the other
 * direction.
 *
 * This implementation below is deliberately not constant time (since we
 * are not aiming for a constant-time keygen), but this is
 * straightforward to fix if deemed necessary.
 */
static void decode_odd(int8_t u[ANTRAG_D], const poly *utilde)
{
    uint8_t umod2 = 0;
    int8_t ui, wi = 0;
    size_t worst_coeff = 0;
    double maxdiff = -1, uitilde, diff;

    for(size_t i=0; i<ANTRAG_D; i++) {
    	uitilde = utilde->coeffs[i].v;
    	ui      = lrint(uitilde);
    	umod2  ^= ui;
    	diff    = fabs(uitilde - (double)ui);
    	if(diff > maxdiff) {
    	    worst_coeff = i;
    	    maxdiff = diff;
    	    if(uitilde > (double)ui)
    		    wi = ui + 1;
    	    else
    		    wi = ui - 1;
    	}
    	u[i] = ui;
    }
    if((umod2 & 1) == 0)
	u[worst_coeff] = wi;
}

static void Simple_Rounding(int8_t u[ANTRAG_D], const poly *utilde)
{
    int8_t ui;
    
    for (size_t i = 0; i < ANTRAG_D; i++) {
        ui = lrint(utilde->coeffs[i].v);
        u[i] = ui;
    }
}

double update_xi(int d, double alpha, double *x, int i, double _r) {
    double sum_other_x = 0.0;
    double sum_other_x_inv = 0.0;

    for (int j = 0; j < d / 2; j++) {
        if (j != i) {
            sum_other_x += x[j];
            sum_other_x_inv += (1.0 / x[j]);
        }
    }

    double lower_bound = 1.0 / (d / 2.0 * alpha * alpha - sum_other_x_inv);
    double upper_bound = d / 2.0 * alpha * alpha - sum_other_x;

	return lower_bound + (upper_bound - lower_bound) * _r;
}

/**
 * Function to update coefficients xi and xj based on joint 
 * conditional distribution conditioned on other coefficients
 * 
 * author: Lauren Kaestle <lk2958@rit.edu>
 */
void update_xi_xj(int d, double alpha, double *x, int i, int j, 
    double sum_other_x, double sum_other_x_inv, 
    double *r, uint64_t *rint, int *idx) {
        
    double xi, xj, sqrt_r1, r2;
    double max_sum = (d / 2.0) * alpha * alpha;
    
    // find min and max xi and xj to build sampling triangle
    double bound1 = max_sum - sum_other_x;
    double bound2 = max_sum - sum_other_x_inv;
    double x_min = (bound1 - sqrt(bound1 * (bound1 - 4.0 / bound2))) / 2.0;
    double x_max = (bound1 + sqrt(bound1 * (bound1 - 4.0 / bound2))) / 2.0;

    while(1) {
        // sample uniformly within triangle, reject if hyperbola requirement not met
        // A = (xmin, xmin), B=(xmin, xmax), C=(xmax, xmin)
        // P = (1-sqrt(r1))A + (sqrt(r1)(1-r2))B + (r2sqrt(r1))C
        sqrt_r1 = sqrt(batch_rng(r, rint, idx, d*2));
        r2 = batch_rng(r, rint, idx, d*2);
        xi = x_min * ((1.0 - sqrt_r1) + sqrt_r1 * (1.0 - r2)) + x_max * r2 * sqrt_r1;
        xj = x_min * ((1.0 - sqrt_r1) + r2 * sqrt_r1) + x_max * sqrt_r1 * (1.0 - r2);
        if (xi > 0 && xj > 0 && 1.0 / xi + 1.0 / xj <= max_sum - sum_other_x_inv) {
            x[i] = xi;
            x[j] = xj;
            break;
        }
    }
}

/**
 * Function to carry out a sequential DE-MC update
 * 
 * For each coefficient, the function computes the difference between the two 
 * randomly selected chains and uses this to compute what the update would be.
 * If the updated coefficients are all still > 0 and meet the sum requirements,
 * the update is carried out. Otherwise, there's no update for this iteration.
 * 
 * author: Lauren Kaestle <lk2958@rit.edu>
 */
void update_demc(int d, double alpha, double *x, double *a, double *b) {
    double gamma = 2.38 / sqrt(d);
    double sum_x = 0.0;
    double sum_x_inv = 0.0;
    double diff[d/2];   // for storing potential updates
    double e[d/2];      // for random numbers (still need to center each around 0)
	uint64_t eint[d/2];
    simple_frand(e, eint, d/2);
    double max_sum = (d / 2) * alpha * alpha;
    for (int i = 0; i < d / 2; i++) {
        diff[i] = x[i] + gamma * (a[i] - b[i]) + ((e[i] - 0.5) * DE_ERR);
        if (diff[i] <= 0.0) {
            return;
        }
        sum_x += diff[i];
        sum_x_inv += 1.0 / diff[i];
        if (sum_x > max_sum || sum_x_inv > max_sum) {
            return; // no update
        }
    }
    for (int i = 0; i < d / 2; i++) {
        x[i] = diff[i];
    }
}

/**
 * Worker function for a single thread when performing parallel DE-MC sampling.
 * An argument indicating this thread's corresponding chain gets passed in, and
 * N updates get performed for it using other randomly selected chains.
 * 
 * author: Lauren Kaestle <lk2958@rit.edu>
 */
void *update_chain(void *args) {
    // get args from demc_args struct
    int thread_num = ((demc_args*)args)->thread_num;
    unsigned int seed = ((demc_args*)args)->seed;
    int d = ((demc_args*)args)->d;
    double (*current)[d / 2] = ((demc_args*)args)->current_chains;
    double (*tmp)[d / 2] = ((demc_args*)args)->tmp_chains;
    double (*other)[d / 2];
    double gamma = 2.38 / sqrt(d);
    double alpha = ((demc_args*)args)->alpha;
    double e, sum_x, sum_x_inv;
    double max_sum = (d / 2) * alpha * alpha;
    int i1, i2;

    for (int i = 0; i < DE_N; i++) {
        // update chain, use info in current chain
        for (int j = 0; j < CHAINS_PER_THREAD; j++) {
            sum_x = 0.0;
            sum_x_inv = 0.0;
            // randomly select two other chains to use
            do {
                i1 = rand_r(&seed) % NUM_CHAINS;
            } while (i1 == thread_num * CHAINS_PER_THREAD + j);
            do {
                i2 = rand_r(&seed) % NUM_CHAINS;
            } while (i2 == thread_num * CHAINS_PER_THREAD + j || i2 == i1);
            for (int k = 0; k < d / 2; k++) {
                e = (((double)rand_r(&seed) / RAND_MAX) - 0.5) * DE_ERR;
                tmp[thread_num * CHAINS_PER_THREAD + j][k] = 
                    current[thread_num * CHAINS_PER_THREAD + j][k] 
                    + gamma * (current[i1][k] - current[i2][k]) + e;
                if (tmp[thread_num * CHAINS_PER_THREAD + j][k] <= 0.0) {
                    for (int l = 0; l < d / 2; l++) {
                        tmp[thread_num * CHAINS_PER_THREAD + j][l] = 
                            current[thread_num * CHAINS_PER_THREAD + j][l];
                    }
                    break;
                }
                sum_x += tmp[thread_num * CHAINS_PER_THREAD + j][k];
                sum_x_inv += 1.0 / tmp[thread_num * CHAINS_PER_THREAD + j][k];
                if (sum_x > max_sum || sum_x_inv > max_sum) {
                    for (int l = 0; l < d / 2; l++) {
                        tmp[thread_num * CHAINS_PER_THREAD + j][l] = 
                            current[thread_num * CHAINS_PER_THREAD + j][l];
                    }
                    break;
                }
            }
        }
        // swap local current and tmp pointers for this thread
        other = current;
        current = tmp;
        tmp = other;
        // wait until all threads finish updating for this iteration
        pthread_barrier_wait(&barrier);
    }
    free(args);
    return NULL;
}

/**
 * Function for generating the secret key using an approach other than FALCON's default
 * try-and-repeat method. Edited to check which algorithm should be used and run the
 * coefficient updating algorithm with the selected approach.
 * 
 * Edited by Lauren Kaestle <lk2958@rit.edu>
 */
int keygen_fg(secret_key *sk, enum Algorithm alg)
{
    double z[ANTRAG_D/2], af[ANTRAG_D/2], ag[ANTRAG_D/2], f[ANTRAG_D], g[ANTRAG_D];
    double ANTRAG_ALPHA_PRIME = ANTRAG_ALPHA + 0.005;
    double Exit_bound = ANTRAG_D * 0.5 * ((ANTRAG_ALPHA_PRIME)*(ANTRAG_ALPHA_PRIME)) * ((double)ANTRAG_Q);
    
    double r[2*ANTRAG_D];
	uint64_t rint[2*ANTRAG_D];

    int trials=0, check;
    double x[ANTRAG_D / 2];
    for (int i = 0; i < ANTRAG_D / 2; i++) {
        x[i] = 1.0;
    }
	
    // edited to allow different approaches
    // remove comments on write_array_to_file to create output file for convergence tests
    if (alg == GIBBS) {
        //write_coeffs_to_file(x, "gibbs_convergence/gibbs.txt");
        for (int k = 0; k < Gibbs_N; k++) {
		    simple_frand(r, rint, ANTRAG_D / 2);
            for (int i = 0; i < ANTRAG_D / 2; i++) {
                x[i] = update_xi(ANTRAG_D, ANTRAG_ALPHA, x, i, r[i]);
            }
            //write_coeffs_to_file(x, "gibbs_convergence/gibbs.txt");
        }
    } else if (alg == BLOCK) {
        //write_coeffs_to_file(x, "blocked_convergence/blocked.txt");
        // calculate sum once at start (instead of each xi and xj update)
        double sum_x = 0.0;
        double sum_x_inv = 0.0;
        int idx = ANTRAG_D * 2;
        for (int i = 0; i < ANTRAG_D / 2; i++) {
            sum_x += x[i];
            sum_x_inv += 1.0 / x[i];
        }
        for (int k = 0; k < Blocked_N; k++) {
            for (int i = 0; i < ANTRAG_D / 2; i += 2) {
                // get sum_other_x(_inv) by subtracting current x values
                sum_x -= x[i] + x[i+1];
                sum_x_inv -= (1.0 / x[i]) + (1.0 / x[i+1]);
                // update xi and xj
                update_xi_xj(ANTRAG_D, ANTRAG_ALPHA, x, i, i+1, sum_x, sum_x_inv, r, rint, &idx);
                // update sum_x and sum_x_inv based on updated xi and xj values
                sum_x += x[i] + x[i+1];
                sum_x_inv += (1.0 / x[i]) + (1.0 / x[i+1]);
            }
            //write_coeffs_to_file(x, "blocked_convergence/blocked.txt");
        }
    } else if (alg == DE) {
        // DE-MC, done sequentially with NUM_CHAINS chains (for now)
        double chains[NUM_CHAINS][ANTRAG_D / 2];
        //char chain_files[NUM_CHAINS][FNAME_SIZE];
        // 1. for each chain, perform an initial update
        for (int k = 0; k < NUM_CHAINS; k++) {
            simple_frand(r, rint, ANTRAG_D / 2);
            for (int i = 0; i < ANTRAG_D / 2; i++) {
                // increase or decrease each element by a little bit
                chains[k][i] = x[i] + (r[i] * 2 * DE_START) - DE_START;
            }
            // store file name for each chain, write initial chain to file
            //snprintf(chain_files[k], FNAME_SIZE, "demc_convergence/chain%d.txt", k);
            //write_coeffs_to_file(chains[k], chain_files[k]);
        }
        // 2. for DE_N iterations, use demc_update
        for (int k = 0; k < DE_N; k++) {
            for (int i = 0; i < NUM_CHAINS; i++) {
                // randomly select two other chains for the update
                int i1, i2;
                do {
                    i1 = rand() % NUM_CHAINS;
                } while (i1 == i);
                do {
                    i2 = rand() % NUM_CHAINS;
                } while (i2 == i || i2 == i1);
                update_demc(ANTRAG_D, ANTRAG_ALPHA, chains[i], chains[i1], chains[i2]);
                // write update to this chain's file
                //write_coeffs_to_file(chains[i], chain_files[i]);
            }
        }
        // 3. select vector to use, start by taking avg for each coord
        double sum_x = 0.0;
        double sum_x_inv = 0.0;
        double max_sum = (ANTRAG_D / 2.0) * ANTRAG_ALPHA * ANTRAG_ALPHA;
        for (int i = 0; i < ANTRAG_D / 2; i++) {
            x[i] = 0.0;
            for (int j = 0; j < NUM_CHAINS; j++) {
                x[i] += chains[j][i];
            }
            x[i] /= NUM_CHAINS;
            sum_x += x[i];
            sum_x_inv += 1.0 / x[i];
        }
        if (sum_x > max_sum || sum_x_inv > max_sum) {
            // if this fails to meet requirements, just select chain randomly
            int i = single_rng() * NUM_CHAINS;
            for (int j = 0; j < ANTRAG_D / 2; j++) {
                x[j] = chains[i][j];
            }
        }
    } else if (alg == DE_PARALLEL) {
        double (*current_chains)[ANTRAG_D / 2] = malloc(NUM_CHAINS * sizeof(*current_chains));
        double (*tmp_chains)[ANTRAG_D / 2] = malloc(NUM_CHAINS * sizeof(*tmp_chains));
        pthread_t threads[NUM_THREADS];
        pthread_barrier_init(&barrier, NULL, NUM_THREADS);

        for (int k = 0; k < NUM_CHAINS; k++) {
            simple_frand(r, rint, ANTRAG_D / 2);
            for (int i = 0; i < ANTRAG_D / 2; i++) {
                // increase or decrease each element by a little bit
                current_chains[k][i] = x[i] + (r[i] * DE_START * 2) - DE_START;
                tmp_chains[k][i] = current_chains[k][i];
            }
        }
        // create threads to work on updating chains
        for (int i = 0; i < NUM_THREADS; i++) {
            // make arg struct indicating start index and with pointers to arrays
            demc_args *args = (demc_args *) malloc(sizeof(demc_args));
            args->current_chains = current_chains;
            args->tmp_chains = tmp_chains;
            args->thread_num = i;
            args->seed = rand();    // generate seeds for RNG randomly
            args->d = ANTRAG_D;
            args->alpha = ANTRAG_ALPHA;
            // start thread, passing in arg struct
            pthread_create(&threads[i], NULL, update_chain, (void*)args);
        }
        // wait for all threads to finish running
        for (int i = 0; i < NUM_THREADS; i++) { 
            pthread_join(threads[i], NULL);
        }
        // if DE_N is odd, results should be in tmp, so move them to current
        if (DE_N % 2 == 1) {
            double (*other)[ANTRAG_D / 2] = tmp_chains;
            tmp_chains = current_chains;
            current_chains = other;
        }
        // get the final result (same as for regular DE-MC)
        double sum_x = 0.0;
        double sum_x_inv = 0.0;
        double max_sum = (ANTRAG_D / 2.0) * ANTRAG_ALPHA * ANTRAG_ALPHA;
        for (int i = 0; i < ANTRAG_D / 2; i++) {
            x[i] = 0.0;
            for (int j = 0; j < NUM_CHAINS; j++) {
                x[i] += current_chains[j][i];
            }
            x[i] /= NUM_CHAINS;
            sum_x += x[i];
            sum_x_inv += 1.0 / x[i];
        }
        if (sum_x > max_sum || sum_x_inv > max_sum) {
            int i = single_rng() * NUM_CHAINS;
            for (int j = 0; j < ANTRAG_D / 2; j++) {
                x[j] = current_chains[i][j];
            }
        }
        pthread_barrier_destroy(&barrier);
        free(current_chains);
        free(tmp_chains);
    } else {
        return -1;
    }
    
    do {
        trials++;
        simple_frand(r, rint, 2*ANTRAG_D);
        // e^(iω)=cos⁡(ω)+i*sin(ω)

        for(size_t i=0; i<ANTRAG_D/2; i++) {
            z[i] = sqrt((double) ANTRAG_Q * x[i]);

            af[i]            = z [i] * cos(M_PI/2*r[i]);              // x
            ag[i]            = z [i] * sin(M_PI/2*r[i]);              // y
            f [i]            = af[i] * cos(2*M_PI*r[i+1*ANTRAG_D/2]); // Real part of z
            f [i+ANTRAG_D/2] = af[i] * sin(2*M_PI*r[i+1*ANTRAG_D/2]); // Imaginary part of z
            g [i]            = ag[i] * cos(2*M_PI*r[i+2*ANTRAG_D/2]); // Real part of z prime
            g [i+ANTRAG_D/2] = ag[i] * sin(2*M_PI*r[i+2*ANTRAG_D/2]); // Imaginary part of z prime
        }

        for(size_t i=0; i<ANTRAG_D; i++) {
            sk->b10.coeffs[i].v = f[i];
            sk->b11.coeffs[i].v = g[i];
        }
        invFFT(&sk->b10);
        invFFT(&sk->b11);

        // Convert real vector to integer vector
        decode_odd(sk->f, &(sk->b10));
        decode_odd(sk->g, &(sk->b11));
        //Simple_Rounding(sk->f, &(sk->b10));
        //Simple_Rounding(sk->g, &(sk->b11));

        for(size_t i=0; i<ANTRAG_D; i++) {
            sk->b10.coeffs[i].v = (double)sk->f[i];
            sk->b11.coeffs[i].v = (double)sk->g[i];
        }

        // Compute the exit condition
        FFT(&sk->b10); // f
        FFT(&sk->b11); // g
        check = 0;

        double zi_sum = 0.0;
        double zi_inv_sum = 0.0;

        for(size_t i=0; i<ANTRAG_D/2; i++) {
            double zi = 
              fpr_sqr(sk->b10.coeffs[i]).v + fpr_sqr(sk->b10.coeffs[i+ANTRAG_D/2]).v +
              fpr_sqr(sk->b11.coeffs[i]).v + fpr_sqr(sk->b11.coeffs[i+ANTRAG_D/2]).v;
            zi_sum = zi_sum + zi;

            double zi_inv = 
              (ANTRAG_Q * ANTRAG_Q) / 
              (fpr_sqr(sk->b10.coeffs[i]).v + fpr_sqr(sk->b10.coeffs[i+ANTRAG_D/2]).v +
              fpr_sqr(sk->b11.coeffs[i]).v + fpr_sqr(sk->b11.coeffs[i+ANTRAG_D/2]).v);
            zi_inv_sum = zi_inv_sum + zi_inv;
        }

        if(zi_sum > Exit_bound || zi_inv_sum > Exit_bound) {
          check = 1;
        }

    } while(check); 
	// write_array_to_file(sk->f, "output.txt");
	// write_array_to_file(sk->g, "output.txt");

    return trials;
}
