/* Price a table of exchangeable groups. No external runtime calls.
   Each group is described by shift, k, number of represented cells, then
   (cell, mask, reversed marginal prices for each set bit) for each cell.
   Group sizes k <= 11. All prices are unsigned 16-bit integers.
   The output, one signed 64-bit integer per group, is unshifted. */
typedef unsigned short u16;
typedef long long i64;
typedef unsigned int u32;
typedef long long idx;
#define KMAX 11
#define SIZE (1<<KMAX)
#define LIMIT (1<<22)
typedef struct { i64 r[6]; } Vec;
static inline unsigned bitcnt(unsigned t){
    unsigned s=0;
    for(;t;t&=t-1)++s;
    return s;
}
static inline i64 high(Vec v){
    i64 a=0;
    for(int r=0;r<6;++r)if(v.r[r]>a)a=v.r[r];
    return a;
}
/* All public integer parameters must correspond to the array shape in ranktag.py.
   Scratch space is provided by the calling process. */
int ranktag(const u16 *src, idx length, idx count, const i64 *matrix, i64 *out,
            i64 *scratch, int mode) {
    Vec *cost=(Vec*)scratch;
    i64 *best=scratch+SIZE*6,*dp=scratch+SIZE*7;
    idx off=0;
    if(length<0 || count<0 || mode<0 || mode>1)return 1;
    for(int j=0;j<160*6;j++)if(matrix[j]<0||matrix[j]>=LIMIT)return 2;
    for(idx g=0;g<count;g++){
        if(off+3>length)return 3;
        int shift=src[off++],k=src[off++],cells=src[off++];
        if(shift>60||k<1||k>KMAX||cells>160)return 4;
        unsigned total=1u<<k;
        for(unsigned a=0;a<total;a++)for(int r=0;r<6;r++)cost[a].r[r]=0;
        i64 full=0;int last=-1;
        for(int it=0;it<cells;it++){
            if(off+2>length)return 5;
            int c=src[off++];unsigned mask=src[off++];
            if(c<=last||c>=160||!mask||mask>=total)return 6;
            last=c;
            const i64 *w=matrix+6*c;
            i64 m=0;for(int r=0;r<6;r++)if(w[r]>m)m=w[r];
            int h=bitcnt(mask);
            if(off+h>length)return 7;
            int a[KMAX],t=0;
            for(int j=0;j<h;j++){
                a[j]=src[off++];
                if(j&&a[j]<a[j-1])return 8;
                t+=a[j];
            }
            full+=t*m;
            if(mode==0){ // Charge each label separately, in its original order.
                unsigned z=mask;
                for(int j=h-1;j>=0;j--,z&=z-1){
                    unsigned e=z&(-z);
                    for(int r=0;r<6;r++)cost[e].r[r]+=w[r]*a[j];
                }
                continue;
            }
            // d_j = j-th forward difference of the cumulative sum at 0.
            // Its sign can vary. For j>=1 the absolute value is <= 2^(j-1) * 65535.
            int d[KMAX+1];d[1]=a[0];
            for(int j=2;j<=h;j++){
                for(int l=0;l<=h-j;l++)a[l]=a[l+1]-a[l];
                d[j]=a[0];
            }
            for(unsigned z=mask;z;z=(z-1)&mask){
                int v=d[bitcnt(z)];
                for(int r=0;r<6;r++)cost[z].r[r]+=w[r]*v;
            }
        }
        if(mode==0){
            for(unsigned z=1;z<total;z<<=1)full-=high(cost[z]);
            if(full<0)return 9;
            out[g]=full;continue;
        }
        // For a subset S, after the subset sum transform, r holds the price of
        // paying for |S intersect mask| smallest amounts at every represented cell.
        for(unsigned e=1;e<total;e<<=1)
            for(unsigned lo=0;lo<total;lo+=e*2)
                for(unsigned i=lo;i<lo+e;i++)
                    for(int r=0;r<6;r++)cost[i+e].r[r]+=cost[i].r[r];
        dp[0]=best[0]=0;
        for(unsigned s=1;s<total;s++){
            i64 price=high(cost[s]);
            if(price>full)return 10;
            best[s]=price;
            // Enumerate the block containing the least bit. The remaining
            // indices form an arbitrary subset of s with the least bit removed.
            unsigned freebits=s&(s-1);
            for(unsigned u=freebits;u;u=(u-1)&freebits){
                i64 v=best[s^u]+dp[u];
                if(v>price)price=v;
            }
            dp[s]=price;
        }
        if(full<dp[total-1])return 11;
        out[g]=full-dp[total-1];
    }
    return off==length ? 0 : 12;
}
