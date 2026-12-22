#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 13
#define K 6
#define TARGET (K+2) /* 8 */

static int combos[1716][K];
static int combos_of_row[N][792][1]; /* unused */
static int ncomb;
static int row_combos[N][792];
static int row_combos_cnt[N];
static uint16_t without_tbl[1716][K]; /* OR of other 5 rows for each slot */

/* profiles */
static int profiles[64][N];
static int nprof;

static int deg[N], rem_cnt[N];

static void gen_profiles_rec(int rem, int maxp, int *parts, int len) {
    if (rem == 0) {
        if (len <= N) {
            int degp[N];
            for (int i=0;i<N;i++) degp[i]=0;
            for (int i=0;i<len;i++) degp[i]=parts[i];
            /* sort desc */
            for (int i=0;i<N;i++) for (int j=i+1;j<N;j++) if (degp[j]>degp[i]) {int t=degp[i];degp[i]=degp[j];degp[j]=t;}
            int a0=0,a1=0,ER=0,a2=0;
            for (int i=0;i<N;i++) { int d=degp[i]; if(d==0)a0++; else if(d==1)a1++; else if(d==2)a2++; if(d>=3) ER += d-2; }
            if (2*a0+a1 != ER) return;
            if (ER > 4) return;
            if (a0+a1 > K) return;
            int t = K - a0 - a1;
            if (a2 < t) return;
            for (int i=0;i<N;i++) profiles[nprof][i]=degp[i];
            nprof++;
        }
        return;
    }
    if (len == N) return;
    for (int p = (rem < maxp ? rem : maxp); p >= 1; p--) {
        parts[len] = p;
        gen_profiles_rec(rem-p, p, parts, len+1);
    }
}

static uint64_t rng_state = 88172645463325252ULL;
static inline uint64_t xrand(void) {
    uint64_t x = rng_state;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    return rng_state = x;
}
static inline int rnd(int m) { return (int)(xrand() % (uint64_t)m); }

static uint16_t B[N];
static uint16_t uni[1716];
static int pen;

static inline int deficit(uint16_t u) {
    int c = __builtin_popcount((unsigned)u);
    return c < TARGET ? TARGET - c : 0;
}

static void init_state(void) {
    for (int i=0;i<N;i++) B[i]=0;
    for (int i=0;i<N;i++) {
        int d = deg[i];
        int chosen = 0;
        while (chosen < d) {
            int j = rnd(N);
            if (!((B[i]>>j)&1)) { B[i] |= (uint16_t)(1u<<j); chosen++; }
        }
    }
    pen = 0;
    for (int ci=0; ci<ncomb; ci++) {
        uint16_t u = 0;
        for (int s=0;s<K;s++) u |= B[combos[ci][s]];
        uni[ci] = u;
        pen += deficit(u);
    }
}

static void recompute_pen(void) {
    pen = 0;
    for (int ci=0; ci<ncomb; ci++) {
        uint16_t u = 0;
        for (int s=0;s<K;s++) u |= B[combos[ci][s]];
        uni[ci] = u;
        pen += deficit(u);
    }
}

static inline void apply_row_change(int i, uint16_t newmask) {
    B[i] = newmask;
    int cnt = row_combos_cnt[i];
    int *rc = row_combos[i];
    for (int z=0; z<cnt; z++) {
        int ci = rc[z];
        /* find slot of i */
        int slot = 0;
        while (combos[ci][slot] != i) slot++;
        int oldd = deficit(uni[ci]);
        uint16_t nu = (uint16_t)(without_tbl[ci][slot] | newmask);
        uni[ci] = nu;
        pen += deficit(nu) - oldd;
    }
}

int main(int argc, char **argv) {
    int seconds_per_profile = (argc>1)? atoi(argv[1]) : 2;
    int *parts = malloc(sizeof(int)*N);
    gen_profiles_rec(26, 26, parts, 0);
    printf("profiles=%d\n", nprof);
    int only[64]; for(int i=0;i<64;i++) only[i]=-1;
    int n_only=0;
    for (int ai=2; ai<argc; ai++) only[n_only++] = atoi(argv[ai]);
    /* combos */
    ncomb = 0;
    for (int a=0;a<N;a++)
    for (int b=a+1;b<N;b++)
    for (int c=b+1;c<N;c++)
    for (int d=c+1;d<N;d++)
    for (int e=d+1;e<N;e++)
    for (int f=e+1;f<N;f++) {
        combos[ncomb][0]=a;combos[ncomb][1]=b;combos[ncomb][2]=c;
        combos[ncomb][3]=d;combos[ncomb][4]=e;combos[ncomb][5]=f;
        for (int s=0;s<K;s++) row_combos[combos[ncomb][s]][row_combos_cnt[combos[ncomb][s]]++] = ncomb;
        ncomb++;
    }
    if (ncomb != 1716) { fprintf(stderr,"ncomb %d\n", ncomb); return 1; }
    for (int ci=0; ci<ncomb; ci++) {
        for (int s=0;s<K;s++) {
            uint16_t u=0;
            for (int t=0;t<K;t++) if (t!=s) u |= (uint16_t)(1u<<combos[ci][t]); /* placeholder */
            without_tbl[ci][s]=0;
        }
    }
    /* without_tbl depends on B, so cannot precompute statically; trick:
       for a move on row i we need OR of the other 5 current rows. We can
       recompute on the fly for each combo: 5 ORs. Still fast enough. */
    int found = 0;
    for (int pi=0; pi<nprof && !found; pi++) {
        if (n_only>0) { int okp=0; for(int z=0;z<n_only;z++) if(only[z]==pi) okp=1; if(!okp) continue; }
        memcpy(deg, profiles[pi], sizeof(deg));
        clock_t tend = clock() + (clock_t)seconds_per_profile * CLOCKS_PER_SEC;
        int best_pen = 1000000; uint16_t bestB[N];
        int restart = 0;
        while (clock() < tend && !found) {
            rng_state = 88172645463325252ULL ^ (uint64_t)(pi*1000003 + restart*7919 + 12345);
            init_state();
            double T0 = 2.5;
            clock_t tstart = clock();
            double dur = (double)(tend - tstart) / CLOCKS_PER_SEC;
            if (dur <= 0.01) dur = 0.01;
            long iters = 0;
            while (clock() < tend) {
                if (pen == 0) { found = 1; memcpy(bestB, B, sizeof(B)); break; }
                /* proposal */
                int i = rnd(N);
                if (deg[i] <= 0 || deg[i] >= N) continue;
                int ones[13], zeros[13], no=0, nz=0;
                for (int j=0;j<N;j++) {
                    if ((B[i]>>j)&1) ones[no++]=j; else zeros[nz++]=j;
                }
                int jout = ones[rnd(no)];
                int jin = zeros[rnd(nz)];
                uint16_t oldmask = B[i];
                uint16_t newmask = (uint16_t)(oldmask ^ (1u<<jout) ^ (1u<<jin));
                /* incremental delta: recompute affected combos directly */
                int delta = 0;
                int cnt = row_combos_cnt[i];
                int *rc = row_combos[i];
                uint16_t newunis[792];
                for (int z=0; z<cnt; z++) {
                    int ci = rc[z];
                    int slot=0; while (combos[ci][slot]!=i) slot++;
                    uint16_t u=0;
                    for (int s=0;s<K;s++) if (s!=slot) u |= B[combos[ci][s]];
                    u |= newmask;
                    newunis[z] = u;
                    delta += deficit(u) - deficit(uni[ci]);
                }
                double frac = (double)(tstart + (long)((double)(tend-tstart)*0.0) - tstart); (void)frac;
                double progress = (double)(clock() - tstart) / (double)(tend - tstart);
                double Temp = T0 * (1.0 - progress);
                if (Temp < 0.03) Temp = 0.03;
                int accept = (delta <= 0) || ((double)rnd(1000000)/(double)1000000 < exp(-(double)delta / Temp));
                if (accept) {
                    B[i] = newmask;
                    for (int z=0; z<cnt; z++) { int ci=row_combos[i][z]; uni[ci]=newunis[z]; }
                    pen += delta;
                    if (pen < best_pen) { best_pen = pen; memcpy(bestB,B,sizeof(B)); }
                }
                iters++;
            }
            if (pen < best_pen) { best_pen=pen; memcpy(bestB,B,sizeof(B)); }
            if (found) break;
            /* record best of restart if low */
            if (best_pen <= 1) {
                printf("PROFILE %d best_pen=%d (iters=%ld)\n", pi, best_pen, iters);
                fflush(stdout);
            }
            restart++;
        }
        if (found) {
            printf("FOUND profile_idx=%d\n", pi);
            printf("profile: ");
            for (int i=0;i<N;i++) printf("%d ", profiles[pi][i]);
            printf("\nrows: ");
            for (int i=0;i<N;i++) {
                printf("[");
                int first=1;
                for (int j=0;j<N;j++) if ((bestB[i]>>j)&1) { if(!first) printf(","); printf("%d",j); first=0; }
                printf("] ");
            }
            printf("\n");
            fflush(stdout);
            /* verify */
            int ok=1;
            for (int ci=0;ci<ncomb;ci++){ uint16_t u=0; for(int s=0;s<K;s++)u|=bestB[combos[ci][s]]; if(__builtin_popcount((unsigned)u)<TARGET) ok=0;}
            printf("verify=%d\n", ok);
        } else {
            printf("profile %d done best_pen=%d profile=", pi, best_pen);
            for(int z=0;z<N;z++) printf("%d ", profiles[pi][z]);
            printf("\nbestrows: ");
            for (int i=0;i<N;i++) {
                printf("[");
                int first=1;
                for (int j=0;j<N;j++) if ((bestB[i]>>j)&1) { if(!first) printf(","); printf("%d",j); first=0; }
                printf("] ");
            }
            printf("\n");
            /* violations */
            for (int ci=0;ci<ncomb;ci++){ uint16_t u=0; for(int s=0;s<K;s++)u|=bestB[combos[ci][s]]; int c=__builtin_popcount((unsigned)u); if(c<TARGET){ printf("viol S="); for(int s=0;s<K;s++) printf("%d,",combos[ci][s]); printf(" union="); for(int j=0;j<N;j++) if((u>>j)&1) printf("%d,",j); printf(" size=%d\n",c);} }
            fflush(stdout);
        }
    }
    if (!found) printf("NO WITNESS FOUND\n");
    return 0;
}
