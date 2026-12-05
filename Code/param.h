#ifndef PARAM_H
#define PARAM_H

#define ANTRAG_D 512
#define ANTRAG_K 320
#define ANTRAG_Q 12289
#define MSG_BYTES 32

#define Gibbs_N 2500
#define Blocked_N 2200
#define DE_N 3000
#define DE_ERR 0.00002
#define DE_START 0.02
#define NUM_CHAINS ((ANTRAG_D * 3) / 4)
#define NUM_THREADS 8
#define CHAINS_PER_THREAD (NUM_CHAINS / NUM_THREADS)
#define FNAME_SIZE 32
 
#if ANTRAG_D == 512
  #define ANTRAG_LOG_D 9
  #define ANTRAG_ALPHA 1.045  // 1.15
#elif ANTRAG_D == 1024
  #define ANTRAG_LOG_D 10
  #define ANTRAG_ALPHA 1.035  //1.23
#endif

#endif
