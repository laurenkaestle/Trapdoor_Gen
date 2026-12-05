#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>  
#include <math.h>  

#include "api.h"
#include "poly.h"
#include "cpucycles.h"
#include "normaldist.h"
#include "randombytes.h"
#include "falcon.h"

int intcmp(const void *x, const void *y)
{
    int ix = *(int*)x, iy = *(int*)y;
    return (ix>iy) - (ix<iy);
}
int uint64cmp(const void *x, const void *y)
{
    uint64_t ix = *(uint64_t*)x, iy = *(uint64_t*)y;
    return (ix>iy) - (ix<iy);
}
int doublecmp(const void *x, const void *y)
{
    double ix = *(double*)x, iy = *(double*)y;
    return (ix>iy) - (ix<iy);
}

int test_falcon() {
  // logn = 9 for Falcon-512
  unsigned logn = 9;

  // initialize shake256
  shake256_context rng;
  if (shake256_init_prng_from_system(&rng) != 0) {
    fprintf(stderr, "Failed to initialize system RNG\n");
    return 1;
  }

  uint8_t privkey[FALCON_PRIVKEY_SIZE(9)];
  uint8_t pubkey[FALCON_PUBKEY_SIZE(9)];
  uint8_t tmp[FALCON_TMPSIZE_KEYGEN(9)];
  
  printf("\n* Generate initial key pair.\n");
  
  int err = falcon_keygen_make(&rng, logn,
    privkey, sizeof(privkey),
    pubkey, sizeof(pubkey),
    tmp, sizeof(tmp)
  );

  if (err != 0) {
    fprintf(stderr, "Keygen failed with error code: %d\n", err);
    return 1;
  }

  printf("  ...done.\n\n");

  #define KEYGEN_TESTS 100
  printf("----------------------------------------------------------\n\n");

  printf("* Benchmarking the scheme.\n\n");
  printf("                       min  lowq  med.  uppq   max  avg.\n");
  printf("----------------------------------------------------------\n");

  double keygen_cycles[KEYGEN_TESTS];
  double keygen_ms[KEYGEN_TESTS];
  double keygen_cycles_avg = 0., keygen_ms_avg = 0.;
  int fails = 0;
  
  for(int i=0; i < KEYGEN_TESTS; ++i){
    clock_t start_time = clock();
    uint64_t start = cpucycles();
    err = falcon_keygen_make(&rng, logn,
      privkey, sizeof(privkey),
      pubkey, sizeof(pubkey),
      tmp, sizeof(tmp)
    );
    if (err != 0) {
      // if some fail, just skip these rounds
      fails++;
      continue;
    }
    uint64_t stop = cpucycles();
    clock_t stop_time = clock();

    keygen_cycles[i]   = (double)(stop - start)/1.0e6;
    keygen_ms[i]       = (double)(stop_time - start_time)*1.0e3/CLOCKS_PER_SEC;
    keygen_cycles_avg += keygen_cycles[i];
    keygen_ms_avg     += keygen_ms[i];
  }
  int passed_tests = KEYGEN_TESTS - fails;
  keygen_cycles_avg /= passed_tests;
  keygen_ms_avg     /= passed_tests;

  qsort(keygen_cycles, KEYGEN_TESTS, sizeof(uint64_t), doublecmp);
  qsort(keygen_ms,     KEYGEN_TESTS, sizeof(double),   doublecmp);
  
  printf("keygen Mcycles       %5.1f %5.1f %5.1f %5.1f %5.1f %5.1f\n",
    keygen_cycles[fails],              keygen_cycles[fails+(passed_tests/4)],
    keygen_cycles[fails+(passed_tests/2)], keygen_cycles[fails+(3*passed_tests/4)],
    keygen_cycles[KEYGEN_TESTS-1], keygen_cycles_avg);
  printf("keygen speed (ms)    %5.1f %5.1f %5.1f %5.1f %5.1f %5.1f\n",
    keygen_ms[fails],              keygen_ms[fails+(passed_tests/4)],
    keygen_ms[fails+(passed_tests/2)], keygen_ms[fails+(3*passed_tests/4)],
    keygen_ms[KEYGEN_TESTS-1], keygen_ms_avg);

  printf("----------------------------------------------------------\n\n");

  return 0;
}

/**
 * Function to test speed and cycles of trapdoor sampling with a specified algorithm
 * 
 * I added the Algorithm enum to check which type of algorithm to use, then edited information
 * printed about the chosen algorithm and what gets passed into keygen_fg accordingly
 * 
 * Edited by Lauren Kaestle <lk2958@rit.edu>
 */
int test_gibbs(enum Algorithm alg){
  srand(time(0));
  seed_rng();
  secret_key sk;
  public_key pk;
  signature s;

  // function pointer based on algorithm choice
  if (alg != GIBBS && alg != BLOCK && alg != DE && alg != DE_PARALLEL) {
    printf("Error: Unknown algorithm type\n");
    return -1;
  }

  printf("Hello world, signature is %s-%u\n", 
    (alg == GIBBS) ? "Gibbs-Falcon" : (alg == BLOCK) ? "Blocked-Gibbs-Falcon" : "DE-MC-Falcon", 
    ANTRAG_D);
  if (alg == DE_PARALLEL) {
    printf("Parallelized version with %d threads\n", NUM_THREADS);
    if (NUM_CHAINS % NUM_THREADS != 0) {
      printf("Number of chains should be divisible by number of threads\n");
      return -1;
    }
  }

  uint8_t m[32] = {0x46,0xb6,0xc4,0x83,0x3f,0x61,0xfa,0x3e,0xaa,0xe9,0xad,0x4a,0x68,0x8c,0xd9,0x6e,0x22,0x6d,0x93,0x3e,0xde,0xc4,0x64,0x9a,0xb2,0x18,0x45,0x2,0xad,0xf3,0xc,0x61};
  
  printf("\n* Generate initial key pair.\n");
  // keygen_full(&sk, &pk);

  int res_trials = keygen_fg(&sk, alg);
  printf("  res_trials = %d\n", res_trials);
  printf("  ...done.\n\n");
 
#define KEYGEN_TESTS 100
  printf("* Test keygen repetitions (alpha=%.3f, tests=%d, N=%d).\n\n",
    ANTRAG_ALPHA, KEYGEN_TESTS, (alg == GIBBS) ? Gibbs_N : (alg == BLOCK) ? Blocked_N : DE_N);

  printf("                       min  lowq  med.  uppq   max  avg.\n");
  printf("----------------------------------------------------------\n");
  fflush(stdout);
  int trials[KEYGEN_TESTS];
  double trialsavg = 0.;
  for(int i=0; i<KEYGEN_TESTS; i++) {
    trials[i] = keygen_fg(&sk, alg);
    trialsavg += trials[i];
  }
  qsort(trials, KEYGEN_TESTS, sizeof(int), intcmp);
  trialsavg /= KEYGEN_TESTS;

  printf("keygen_fg repetitions %4d %5d %5d %5d %5d %5.2f\n",
    trials[0], trials[KEYGEN_TESTS/4], trials[KEYGEN_TESTS/2],
    trials[3*KEYGEN_TESTS/4], trials[KEYGEN_TESTS-1], trialsavg);
  fflush(stdout); 

  printf("----------------------------------------------------------\n\n");

  printf("* Benchmarking the scheme.\n\n");
  printf("                       min  lowq  med.  uppq   max  avg.\n");
  printf("----------------------------------------------------------\n");

  double keygen_cycles[KEYGEN_TESTS];
  double keygen_ms[KEYGEN_TESTS];
  double keygen_cycles_avg = 0., keygen_ms_avg = 0.;
  
  for(int i=0; i < KEYGEN_TESTS; ++i){
    clock_t start_time = clock();
    uint64_t start = cpucycles();
    // keygen_full(&sk, &pk);
    keygen_fg(&sk, alg);
    uint64_t stop = cpucycles();
    clock_t stop_time = clock();

    keygen_cycles[i]   = (double)(stop - start)/1.0e6;
    keygen_ms[i]       = (double)(stop_time - start_time)*1.0e3/CLOCKS_PER_SEC;
    keygen_cycles_avg += keygen_cycles[i];
    keygen_ms_avg     += keygen_ms[i];
  }
  keygen_cycles_avg /= KEYGEN_TESTS;
  keygen_ms_avg     /= KEYGEN_TESTS;

  qsort(keygen_cycles, KEYGEN_TESTS, sizeof(uint64_t), doublecmp);
  qsort(keygen_ms,     KEYGEN_TESTS, sizeof(double),   doublecmp);
  
  printf("keygen Mcycles       %5.1f %5.1f %5.1f %5.1f %5.1f %5.1f\n",
    keygen_cycles[0],              keygen_cycles[KEYGEN_TESTS/4],
    keygen_cycles[KEYGEN_TESTS/2], keygen_cycles[3*KEYGEN_TESTS/4],
    keygen_cycles[KEYGEN_TESTS-1], keygen_cycles_avg);
  printf("keygen speed (ms)    %5.1f %5.1f %5.1f %5.1f %5.1f %5.1f\n",
    keygen_ms[0],              keygen_ms[KEYGEN_TESTS/4],
    keygen_ms[KEYGEN_TESTS/2], keygen_ms[3*KEYGEN_TESTS/4],
    keygen_ms[KEYGEN_TESTS-1], keygen_ms_avg);

  printf("----------------------------------------------------------\n\n");

  return 0;
}

/**
 * Function to perform key generation and write results of each iteration
 * to an output file for convergence calculations. Before running this,
 * make sure the calls to write_coeffs_to_file are not commented out and any
 * folders that will store output exist.
 * 
 * author: Lauren Kaestle <lk2958@rit.edu>
 */
void generate_outfile(enum Algorithm alg) {
  secret_key sk;
  printf("\n* Generate key pair and output file.\n");
  int res_trials = keygen_fg(&sk, alg);
  printf("  res_trials = %d\n", res_trials);
  printf("  ...done.\n\n");
  printf("----------------------------------------------------------\n\n");
}

/**
 * This program can be used to test any of the implemented approaches by
 * calling the test_gibbs function with the enum value for the algorithm
 * you want to test. If you want to call generate_outfile, un-comment out
 * the lines in keygen.c for writing coefficients to an output file.
 * 
 * author: Lauren Kaestle <lk2958@rit.edu>
 */
int main(){
  printf("----------------------------------------------------------\n\n");

  //test_falcon();
  //test_gibbs(GIBBS);
  //test_gibbs(BLOCK);
  //test_gibbs(DE);
  test_gibbs(DE_PARALLEL); 
  //generate_outfile(GIBBS); 
  //generate_outfile(BLOCK);
  //generate_outfile(DE);
  
  return 0;
}
