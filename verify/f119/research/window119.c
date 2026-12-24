// F119. All integer. gcc -std=c11 -O3 window119.c -lgmp -o window119
#include <gmp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>
#define REQUIRE(x) do{if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);exit(1);}}while(0)
enum { LEAF=16, DIG=52, DEPTH=22 };
static unsigned long G[DEPTH+1],D[DEPTH+1],cut[DEPTH+1];
static mpz_t factor[DEPTH+1],tmp[DEPTH+1];
static uint64_t visits, leaves, near, closest=UINT64_MAX, loc;
static const uint64_t unit=UINT64_C(1)<<DIG;
static int audit;
static void walk(unsigned long start,int i,const mpz_t m){
 if(!i){
   __uint128_t v=0;size_t n=0;
   REQUIRE(mpz_sgn(m)>=0 && mpz_sizeinbase(m,2)<=DIG+LEAF);
   mpz_export(&v,&n,-1,sizeof(v),0,0,m);REQUIRE(n<=1);
   leaves++;
   for(unsigned j=0;j<LEAF;j++){
     const uint64_t z=(uint64_t)v&(unit-1);
     uint64_t dist=z<=unit/2?z:unit-z;
     if(dist<closest){closest=dist;loc=start+j;}
     if(dist<=4096) {near++;fprintf(stderr,"inspect %lu\n",start+j);}
     if(audit){
       mpz_t a;mpz_init(a);mpz_ui_pow_ui(a,3,start+j);
       mpz_fdiv_q_2exp(a,a,start+j-DIG);
       uint64_t err=(mpz_get_ui(a)-z)&(unit-1);
       REQUIRE(err<2048);mpz_clear(a);
     }
     v=v*3>>1;
   }
   visits+=LEAF;return;
 }
 unsigned long h=LEAF<<(i-1);
 mpz_fdiv_q_2exp(tmp[i],m,D[i]);
 mpz_fdiv_r_2exp(tmp[i],tmp[i],cut[i]);
 walk(start,i-1,tmp[i]);
 mpz_mul(tmp[i],m,factor[i]);
 mpz_fdiv_q_2exp(tmp[i],tmp[i],h+D[i]);
 mpz_fdiv_r_2exp(tmp[i],tmp[i],cut[i]);
 walk(start+h,i-1,tmp[i]);
}
int main(int argc,char**argv){
 REQUIRE(argc==3&&sizeof(unsigned long)==8);
 unsigned long start=strtoul(argv[1],NULL,10);int dep=atoi(argv[2]);
 REQUIRE(0<=dep&&dep<=DEPTH&&start>=100&&start<(1UL<<32));
 unsigned long len=LEAF<<dep;audit=dep<=9&&start<50000;
 mpz_t r;mpz_init(r);G[0]=DIG;
 for(int i=1;i<=dep;i++){
   unsigned long h=LEAF<<(i-1);D[i]=1+(117*h+199)/200;
   G[i]=G[i-1]+D[i];cut[i]=h+G[i-1];
   mpz_init(tmp[i]);mpz_init(factor[i]);
   if(i==1)mpz_ui_pow_ui(factor[i],3,h);else mpz_mul(factor[i],factor[i-1],factor[i-1]);
   REQUIRE(mpz_sizeinbase(factor[i],2)<h+D[i]);
 }
 mpz_ui_pow_ui(r,3,start);
 if(start>=G[dep])mpz_fdiv_q_2exp(r,r,start-G[dep]);else mpz_mul_2exp(r,r,G[dep]-start);
 mpz_fdiv_r_2exp(r,r,len+G[dep]);
 walk(start,dep,r);
 REQUIRE(visits==len&&leaves==len/16&&near==0);
 printf("%lu %lu %lu %"PRIu64" %"PRIu64" %"PRIu64" %"PRIu64" %"PRIu64" PASS\n",start,start+len-1,G[dep],leaves,visits,near,closest,loc);
 for(int i=1;i<=dep;i++){mpz_clear(factor[i]);mpz_clear(tmp[i]);}
 mpz_clear(r);return 0;
}
