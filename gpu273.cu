// Extra lower rebate for sifted q*d terms above 10^11, never a primality certificate.
using u32=unsigned int;
using u64=unsigned long long;
struct Sample{u64 n;u32 dz[CAP];};
struct Prime{u64 inv;u32 p,start;};
static __device__ __forceinline__ bool pass2(u64 m){
  // Preconditions: odd, 2e11 < m < 2^62.
  u64 inv=m;
  #pragma unroll
  for(int i=0;i<5;i++)inv*=2-inv*m;
  u64 y=__double2ull_rz(18446744073709551616.0/__ull2double_rn(m));
  u64 r=0-m*y;
  if(r>>63)r+=m;
  if(r>=m)r-=m;
  u64 x=r,h=m+m;
  u64 bits=m-1;
  int k=__clzll(bits);
  bits<<=k;
  #pragma unroll 1
  for(int i=k;i<64;i++){
     u64 b=x*x*inv;
     x=m+__umul64hi(x,x)-__umul64hi(b,m);
     if(bits>>63)x+=x;
     if(x>=h)x-=h;
     bits+=bits;
  }
  if(x>=m)x-=m;
  return x==r;
}
extern "C" __global__ void gain273(const Sample* __restrict__ rows,int total,
 const Prime* __restrict__ p,int p97,int pn,
 const u32* __restrict__ masks,const u32* __restrict__ values,
 const u32* __restrict__ edges,const u32* __restrict__ starts,int H,
 int xpow,u64* tally,int verify,u32* dbg){
   int w=threadIdx.x/32,l=threadIdx.x%32;
   int id=blockIdx.x*WARPS+w;
   if(id>=total)return;
   __shared__ u64 cost[WARPS][CAP+1];
   __shared__ u32 vals[WARPS][NX];
   u64 n=rows[id].n;
   u32 a[NX/1024],b[NX/1024];
   #pragma unroll
   for(int k=0;k<NX/1024;k++)a[k]=~0u;

   #pragma unroll 1
   for(int j=0;j<p97;j++){
      Prime z=p[j];u32 v=u32(n)-u32(__umul64hi(n,z.inv))*z.p;
      if(v>=z.p)v-=z.p;
      #pragma unroll
      for(int k=0;k<NX/1024;k++)a[k]&=masks[z.start+v*(NX/32)+32*k+l];
   }
   #pragma unroll
   for(int k=0;k<NX/1024;k++)b[k]=a[k];
   #pragma unroll 1
   for(int j=p97;j<pn;j++){
      Prime z=p[j];u32 v=u32(n)-u32(__umul64hi(n,z.inv))*z.p;
      if(v>=z.p)v-=z.p;
      #pragma unroll
      for(int k=0;k<NX/1024;k++)b[k]&=masks[z.start+v*(NX/32)+32*k+l];
   }
   #pragma unroll 1
   for(int k=0;k<NX/1024;k++){
      u32 bb=b[k],res=bb;
      while(bb){
          int h=__ffs(bb)-1;
          int i=k*1024+l+32*h;
          if(i>=xpow)break;
          u64 m=n*values[i]+1;
          if(m<(1ull<<62)&&!pass2(m))res^=1u<<h;
          bb&=bb-1;
      }
      #pragma unroll
      for(int h=0;h<32;h++){
         int i=k*1024+l+32*h;
         vals[w][i]=((a[k]>>h)&1)+(((res>>h)&1)<<16);
      }
   }
   // Inclusive second prefix of nonnegative point masses.
   u64 off=0,soo=0;
   #pragma unroll
   for(int k=0;k<CAP;k+=32){
     u64 f=rows[id].dz[l+k];
     #pragma unroll
     for(int i=1;i<32;i*=2){
        u64 t=__shfl_up_sync(~0u,f,i);
        if(l>=i)f+=t;
     }
     f+=off;off=__shfl_sync(~0u,f,31);
     #pragma unroll
     for(int i=1;i<32;i*=2){
        u64 t=__shfl_up_sync(~0u,f,i);
        if(l>=i)f+=t;
     }
     f+=soo;soo=__shfl_sync(~0u,f,31);
     cost[w][l+k+1]=f;
   }
   if(l==0)cost[w][0]=0;
   __syncwarp();
   for(int t=0;t<H;t++){
      int right=starts[t+1];
      for(int j=starts[t]+l;j<right;j+=32){
          u32 e=edges[j];
          vals[w][e>>16]+=vals[w][e&65535];
      }
      __syncwarp();
   }
   u64* out=tally+(id&(GROUPS-1))*NX;
   #pragma unroll 4
   for(int j=l;j<NX;j+=32){
      u32 c=vals[w][j];
      if(verify)dbg[id*NX+j]=c;
      u64 d=cost[w][c&65535]-cost[w][c>>16];
      if(d)atomicAdd(out+j,d);
   }
}
