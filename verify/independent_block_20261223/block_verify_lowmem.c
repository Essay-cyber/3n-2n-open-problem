/* Independent exact D=1 block certificate audit.  No input certificates.
 * Build: gcc -O2 -Wall -Wextra block_verify.c -lgmp -o block_verify
 * Run: ./block_verify 12000000000 > block_log.csv
 * Optional second argument: first N of a separate run (join with a verified
 * preceding contiguous run). For the full proof use N=4096 (default).
 */
#include <gmp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>
#include <time.h>
#include <assert.h>
#include <limits.h>
int main(int argc,char **argv) {
 if (argc<2) return 2;
 unsigned long limit=strtoul(argv[1],0,10), N=argc>2?strtoul(argv[2],0,10):4096;
 if (N<4096 || limit<N || limit>1000000000000UL || ULONG_MAX<UINT64_MAX) return 2;
 mpz_t p,r,t,u;mpz_inits(p,r,t,u,NULL);
 mpz_ui_pow_ui(t,3,1000);mpz_set_ui(u,1);mpz_mul_2exp(u,u,1585);
 if(mpz_cmp(t,u)>=0)return 3;
 if(argc==2){
   mpz_set_ui(p,9);
   for(unsigned long n=2;n<N;n++){
     mpz_fdiv_r_2exp(r,p,n);mpz_set_ui(t,1);mpz_mul_2exp(t,t,n);mpz_sub(t,t,r);mpz_mul_2exp(t,t,n);
     if(mpz_cmp(t,p)<=0){fprintf(stderr,"FAIL prefix %lu\n",n);return 4;}
     mpz_mul_ui(p,p,3);
   }
   fprintf(stderr,"Direct upper-side prefix 2..%lu PASS\n",N-1);
 }
 puts("N,E,H,upper64_hex,seconds");fflush(stdout);
 while(N<=limit) {
   unsigned long E=N+N/4;if(E>limit)E=limit;
   unsigned long H=(1585UL*E-1000UL*N+999)/1000;
   if(H>=N-64){fprintf(stderr,"FAIL insufficient gap %lu\n",N);return 5;}
   double start=(double)clock()/CLOCKS_PER_SEC;
   mpz_ui_pow_ui(p,3,E);
   unsigned long word=0;
   for(unsigned int b=0;b<64;b++) if(mpz_tstbit(p,N-64+b))word|=1UL<<b;
   /* If 3^E mod 2^N has any zero among these 64 high bits,
      its distance to the upper boundary is > 2^(N-64) > 2^H. */
   if(word==ULONG_MAX){fprintf(stderr,"FAIL block %lu..%lu\n",N,E);return 6;}
   printf("%lu,%lu,%lu,%016lx,%.3f\n",N,E,H,word,(double)clock()/CLOCKS_PER_SEC-start);fflush(stdout);
   N=E+1;
 }
 mpz_clears(p,r,t,u,NULL);return 0;
}
