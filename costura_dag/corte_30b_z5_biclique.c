// Busqueda exacta de max biclique en Z5 = complemento de incidencia de PG(2,5)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef struct { int x,y,z; } Pt;
static Pt pts[40], lns[40];
static int v;
static uint32_t lmask[40]; // mascara de puntos incidentes con la recta L
static int comb[10];
static int s_target;
static int best_ext, best_count;
static uint32_t best_mask;
static long long checked;

static int norm_canon(int x,int y,int z,int *ox,int *oy,int *oz){
    // primer coordenada no nula normalizada a 1
    int inv=0;
    if(x){ int c=x; if(c<0)c+=5; inv=1; while((c*inv)%5!=1) inv++; *ox=1; *oy=(y*inv)%5; *oz=(z*inv)%5; return 1; }
    else if(y){ int c=y; if(c<0)c+=5; inv=1; while((c*inv)%5!=1) inv++; *ox=0; *oy=1; *oz=(z*inv)%5; return 1; }
    else if(z){ *ox=0; *oy=0; *oz=1; return 1; }
    return 0;
}

static void eval_mask(uint32_t sm){
    checked++;
    int ext=0;
    for(int L=0;L<v;L++) if((lmask[L]&sm)==0) ext++;
    if(ext>best_ext){ best_ext=ext; best_count=1; best_mask=sm; best_count=1; }
    else if(ext==best_ext) best_count++;
}

static void rec(int depth,int start){
    if(depth==s_target){ uint32_t m=0; for(int i=0;i<depth;i++) m|=1u<<comb[i]; eval_mask(m); return; }
    int need=s_target-depth;
    for(int p=start;p<=v-need;p++){ comb[depth]=p; rec(depth+1,p+1); }
}

int main(int argc,char**argv){
    if(argc<2){ fprintf(stderr,"uso: %s s\n",argv[0]); return 1; }
    s_target=atoi(argv[1]);
    v=0;
    for(int x=0;x<5;x++) for(int y=0;y<5;y++) for(int z=0;z<5;z++){
        int ox,oy,oz;
        if(norm_canon(x,y,z,&ox,&oy,&oz)){
            int exists=0;
            for(int i=0;i<v;i++) if(pts[i].x==ox&&pts[i].y==oy&&pts[i].z==oz) exists=1;
            if(!exists){ pts[v].x=ox; pts[v].y=oy; pts[v].z=oz; v++; }
        }
    }
    if(v!=31){ fprintf(stderr,"v=%d no 31\n",v); return 2; }
    for(int i=0;i<v;i++){ lns[i]=pts[i]; }
    for(int L=0;L<v;L++){
        uint32_t m=0;
        for(int p=0;p<v;p++){
            int d=(pts[p].x*lns[L].x+pts[p].y*lns[L].y+pts[p].z*lns[L].z)%5;
            if(d==0) m|=1u<<p;
        }
        lmask[L]=m;
        if(__builtin_popcount(m)!=6){ fprintf(stderr,"recta %d tam %d\n",L,__builtin_popcount(m)); return 3; }
    }
    best_ext=-1; best_count=0; best_mask=0; checked=0;
    rec(0,0);
    printf("s=%d max_ext=%d count=%d checked=%lld mask=0x%08x\n",s_target,best_ext,best_count,checked,best_mask);
    printf("points");
    for(int p=0;p<v;p++) if((best_mask>>p)&1) printf(" %d",p);
    printf("\nlines");
    for(int L=0;L<v;L++) if((lmask[L]&best_mask)==0) printf(" %d",L);
    printf("\n");
    return 0;
}
