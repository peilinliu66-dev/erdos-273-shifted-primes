/* Exact subset maximization as in ranktag.c with a componentwise
   upper bound on every unpriced subpartition.  Requires AVX512F/DQ/VL.
   Use rapidrank.py for validated matrix setup and scratch allocation. */
#include <immintrin.h>
typedef unsigned short u16;
typedef long long i64;
typedef unsigned int u32;
typedef __m512i Vec;
#define KMAX 11
#define SIZE (1<<KMAX)
#define LIMIT (1<<22)
#define INF (1LL<<60)
static inline int bitcnt(unsigned t){return __builtin_popcount(t);}
typedef struct {
    i64 g;
    i64 ub;
    i64 dp;
} Price;
static i64 solve(Price *p,unsigned s) {
    if(p[s].dp>=0)return p[s].dp;
    i64 v=p[s].g;
    if(v!=p[s].ub){
        unsigned f=s&(s-1);
        for(unsigned u=f;u;u=(u-1)&f){
            i64 a=p[s^u].g;
            if(a+p[u].ub<=v)continue;
            i64 z=a+solve(p,u);
            if(z>v)v=z;
            if(v==p[s].ub)break;
        }
    }
    p[s].dp=p[s].ub=v;
    return v;
}
static inline i64 high(Vec v) {
    return _mm512_mask_reduce_max_epi64(63,v);
}
int rapidr(const u16 *src, i64 length, i64 count, const i64 *matrix, i64 *out,
            i64 *scratch, int mode) {
    Vec *cost=(Vec*)scratch;
    Price *p=(Price*)(scratch+SIZE*8);
    i64 off=0;
    if(length<0||count<0||mode!=1||((unsigned long long)scratch&63))return 1;
    for(int j=0;j<160;j++){
        i64 h=0;
        for(int r=0;r<6;r++){
            i64 w=matrix[8*j+r];if(w<0||w>=LIMIT)return 2;
            h=w>h?w:h;
        }
        if(matrix[8*j+6]!=h||matrix[8*j+7]!=0)return 13;
    }
    for(i64 g=0;g<count;g++){
        if(off+3>length)return 3;
        int shift=src[off++],k=src[off++],cells=src[off++];
        if(shift>60||k<1||k>KMAX||cells>160)return 4;
        unsigned total=1u<<k;
        for(unsigned a=0;a<total;a++)cost[a]=_mm512_setzero_si512();
        int last=-1;
        for(int it=0;it<cells;it++){
            if(off+2>length)return 5;
            int c=src[off++];unsigned mask=src[off++];
            if(c<=last||c>=160||!mask||mask>=total)return 6;
            last=c;
            Vec w=_mm512_loadu_si512((void*)(matrix+8*c));
            int h=bitcnt(mask);
            if(off+h>length)return 7;
            if(h==1){
                Vec v=_mm512_set1_epi32((int)src[off++]);
                cost[mask]=_mm512_add_epi64(cost[mask],_mm512_mul_epi32(w,v));
                continue;
            }
            int a[KMAX];
            for(int j=0;j<h;j++){
                a[j]=src[off++];
                if(j&&a[j]<a[j-1])return 8;
            }
            int d[KMAX+1];d[1]=a[0];
            for(int j=2;j<=h;j++){
                for(int l=0;l<=h-j;l++)a[l]=a[l+1]-a[l];
                d[j]=a[0];
            }
            for(unsigned z=mask;z;z=(z-1)&mask){
                Vec v=_mm512_set1_epi32(d[bitcnt(z)]);
                cost[z]=_mm512_add_epi64(cost[z],_mm512_mul_epi32(w,v));
            }
        }
        for(unsigned e=1;e<total;e<<=1)
            for(unsigned lo=0;lo<total;lo+=e*2)
                for(unsigned i=lo;i<lo+e;i++)
                    cost[i+e]=_mm512_add_epi64(cost[i+e],cost[i]);
        p[0].g=p[0].ub=p[0].dp=0;
        for(unsigned s=1;s<total;s++){
            Vec t=cost[s];
            p[s].g=high(t);
            p[s].ub=t[6];
            p[s].dp=-1;
            if(p[s].g>p[s].ub)return 10;
        }
        i64 full=p[total-1].ub;
        i64 best=solve(p,total-1);
        if(full<best)return 11;
        out[g]=full-best;
    }
    return off==length ? 0 : 12;
}
