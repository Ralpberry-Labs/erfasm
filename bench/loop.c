/* Spin one kernel for a while, for profilers; also reports the clock speed and cycles per call. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "erfa.h"
#ifdef __APPLE__
#include <pthread.h>
#define FAST_CORE() pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0)     /* keep off the efficiency cores */
#else
#define FAST_CORE() (void)0
#endif
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC_RAW,&t);return t.tv_sec*1e9+t.tv_nsec;}
int main(int c,char**v){ const char*f=c>1?v[1]:"nut00a"; double sec=c>2?atof(v[2]):2,ghz=0; FAST_CORE();
#ifdef __aarch64__
 for(int r=0;r<60;r++){ long n=20000000; double t0=now(); __asm__ volatile("1: subs %0,%0,#1\n b.ne 1b\n":"+r"(n)::"cc"); double g=20000000/(now()-t0); if(g>ghz)ghz=g; }
#endif
 double best=1e30,s=0,end=now()+sec*1e9; long k=0; while(now()<end){ double t0=now(); for(int i=0;i<200;i++,k++){ double a,b,h[2][3],p[2][3],d=(k%4096)*7.31;
  if(!strcmp(f,"nut00a")) eraNut00a(2451545.,d,&a,&b); else if(!strcmp(f,"epv00")) { eraEpv00(2451545.,d,h,p); a=h[0][0]; } else if(!strcmp(f,"xy06")) eraXy06(2451545.,d,&a,&b); else a=eraDtdb(2451545.,d,.3,1.2,5000.,3000.); s+=a; }
  double e=(now()-t0)/200; if(e<best)best=e; }
 printf("%-7s %.0f ns = %.0f cycles at %.2f GHz (%g)\n",f,best,best*ghz,ghz,s); }
