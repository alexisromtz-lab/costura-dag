#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#define V 91
#define L 91
#define DEG 10
static int inc[V][DEG];
static int S[V], cnt[L];
static unsigned long long rng_state;
static inline unsigned long long xrand(void){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state; }
static inline double urand(void){ return (xrand()>>11)*(1.0/9007199254740992.0); }
static inline int rintn(int n){ return (int)(xrand()% (unsigned long long)n); }
int main(int argc,char**argv){
  FILE*f=fopen("z9_inc.txt","r"); if(!f){perror("open");return 1;}
  for(int p=0;p<V;p++) for(int d=0;d<DEG;d++) if(fscanf(f,"%d",&inc[p][d])!=1) return 2;
  fclose(f);
  int seconds = argc>1?atoi(argv[1]):60;
  rng_state = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  time_t end=time(NULL)+seconds;
  int best=-1; int bestS[V]; memset(bestS,0,sizeof(bestS));
  long long iters=0, restarts=0;
  while(time(NULL)<end){
    restarts++;
    memset(S,0,sizeof(S)); memset(cnt,0,sizeof(cnt));
    int chosen=0;
    while(chosen<20){ int p=rintn(V); if(!S[p]){ S[p]=1; chosen++; for(int d=0;d<DEG;d++) cnt[inc[p][d]]++; } }
    int n0=0; for(int l=0;l<L;l++) if(cnt[l]==0) n0++;
    double T0=1.5, T1=0.02; time_t t0=time(NULL);
    while(time(NULL)<end){
      double frac=(double)(time(NULL)-t0)/(double)(seconds/3>0?seconds/3:1); if(frac>1) frac=1;
      double T=T0*pow(T1/T0,frac);
      int pout; do{ pout=rintn(V); }while(!S[pout]);
      int pin; do{ pin=rintn(V); }while(S[pin]);
      int dn=0;
      for(int d=0;d<DEG;d++){ int l=inc[pout][d]; if(cnt[l]==1) dn--; cnt[l]--; }
      for(int d=0;d<DEG;d++){ int l=inc[pin][d]; if(cnt[l]==0) dn++; cnt[l]++; }
      if(dn>=0 || urand()<exp((double)dn/T)){ S[pout]=0; S[pin]=1; n0+=dn; }
      else { for(int d=0;d<DEG;d++) cnt[inc[pin][d]]--; for(int d=0;d<DEG;d++) cnt[inc[pout][d]]++; }
      iters++;
      if(n0>best){ best=n0; memcpy(bestS,S,sizeof(S));
        printf("best %d n0=%d iters=%lld restarts=%lld\n",best,n0,iters,restarts); fflush(stdout);
        if(best>=20){ goto done; }
      }
      if(time(NULL)-t0 > seconds/3) break;
    }
  }
done:
  printf("FINAL best=%d iters=%lld restarts=%lld\n",best,iters,restarts);
  printf("S:"); for(int p=0;p<V;p++) if(bestS[p]) printf(" %d",p); printf("\n");
  return 0;
}
