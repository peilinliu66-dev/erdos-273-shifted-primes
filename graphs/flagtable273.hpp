// Joint 2 & 3 compression for the entire enlarged candidate family.
using I128=__int128_t;
using Dense=array<array<array<u64,8>,4>,5>;
Q loearly;
Cell lolate;
void loadlower(){
    const char *path=getenv("LOW_MODEL");
    if(!path)return;
    ifstream f(path);assert(f&&tables[0].parts==4);
    for(int j=0;j<384;j++){f>>loearly[j];assert(f&&loearly[j]<=tables[0].fee[j]);}
    for(int j=0;j<96;j++){f>>lolate[j];assert(f&&lolate[j]<=rate[j]);}
}
// Positive fixed point with outward rounding. A cylinder amount has unit
// 2^-38. Each survival coefficient has unit 2^-24. Every product uses
// fewer than 64 bits because gross < 1/2 and all coefficients <= 1.
namespace fast {
constexpr u64 Q=1ULL<<24,L=1ULL<<38;
using Eight=array<u64,8>;
alignas(64) static Eight bins[25][144],value[25][144];
static int address[25][144],D[25];
static int id[5][5];
static u64 lbase[144],pr[3][144],pl[3][144];
inline u64 mul(u64 a,u64 b){return (a*b+(Q-1))>>24;}
void setup(){
   for(int i=0;i<n;i++){
      lbase[i]=ceildiv((u128)w[i]*L,H);
      u64 den[3]={u64(depcount[i]),u64(rowcount[i]),u64(colcount[i])};
      for(int j=0;j<3;j++){pl[j][i]=Q/den[j];pr[j][i]=(Q+den[j]-1)/den[j];}
   }
   for(int x0=0;x0<5;x0++)for(int x1=0;x1<4;x1++){
      int d=(2<<min(x0,3))*(x1==0?1:x1==1?3:9),c=x0*4+x1;
      D[c]=d;id[x0][x1]=c;
      for(int i=0;i<n;i++)address[c][i]=x[i]%d;
      memset(bins[c],0,sizeof(Eight)*d);
   }
}
template<bool init>inline void refresh(int i){
    u64 f[5];
    for(int p=0;p<5;p++)f[p]=ceildiv((u128)surv[p][i]*Q,S);
    u64 x2[2]={f[0],Q},x3[2]={f[1],Q};
    Eight u[2][2],aggregate{};
    for(int s=0;s<cap::np[i];s++){
        auto&t=cap::pol[i][s];
        u64 k[2][3][2];
        for(int a=0;a<2;a++)for(int p=0;p<3;p++){
            u64 m=(a?t.q:t.q0)[p+2],v=Q/m;
            k[a][p][0]=max(v,f[p+2])-v;k[a][p][1]=(Q+m-1)/m;
        }
        for(int a=0;a<2;a++)for(int b=0;b<2;b++){
            u64 base=mul(mul(lbase[i],k[a][0][a]),k[a][1][b]);
            for(int c=0;c<2;c++)aggregate[a*4+b*2+c]+=t.mult*mul(base,k[a][2][c]);
        }
    }
    for(int h=0;h<8;h++){
        u64 vm=(aggregate[h]+cap::unit-1)/cap::unit;
        u[1][1][h]=vm;u[0][1][h]=mul(vm,f[0]);
        u[1][0][h]=mul(vm,f[1]);u[0][0][h]=mul(u[0][1][h],f[1]);
    }
    for(int a=0;a<5;a++)for(int b=0;b<4;b++){
        int t=a*4+b;
        auto &branch=bins[t][address[t][i]],&last=value[t][i],&amount=u[a==4][b==3];
        for(int j=0;j<8;j++){
            if(init)branch[j]+=amount[j];
            else branch[j]=branch[j]-last[j]+amount[j];
            last[j]=amount[j];
        }
    }
}
void begin(){
    setup();
    for(int i=0;i<n;i++)refresh<true>(i);
}
void change(const vector<Remap>&s){
    for(auto&r:s)refresh<false>(r.index);
}
}
// Prefix prices conditional on T2=4 vs T2>=5 and T3=2 vs T3>=3.
// In the shallower bins average irrelevant flags before maximizing.
using Volume=array<array<array<u64,8>,5>,6>;
struct Cell160{u64 upper,lower,err;int ir,prob;};
Cell160 q160[5][4][8];
void load160(){
    loadlower();
    for(int a=0;a<5;a++)for(int b=0;b<4;b++)for(int h=0;h<8;h++){
        int i=min(a,3)*24+min(b,2)*8+h;
        auto &z=q160[a][b][h];
        int m=(a>=3)+2*(b>=2),specific=(a==4)+2*(b==3);
        // 6 times the probability of the conditional mask stratum.
        int p=0;u64 x=0,y=0;
        for(int j=0;j<4;j++)if((j&m)==specific){
            p+=j<2?2:1;
            x+=tables[0].fee[j*96+i];y+=loearly[j*96+i];
        }
        assert(p>0&&y<=x);
        z={ceildiv(u128(x)*6,p),(u64)(u128(y)*6/p),ceildiv(u128(err[i])*6,p),i,p};
        assert(z.upper<300*S&&z.err<100*S);
    }
}
u64 pooled(){
    Volume C{};
    for(int a=0;a<5;a++)for(int b=0;b<4;b++){
        int t=a*4+b;
        fast::Eight v{};
        for(int j=0;j<fast::D[t];j++)for(int h=0;h<8;h++)v[h]=max(v[h],fast::bins[t][j][h]);
        u64 scale=fast::L*(a==4?2:1)*(b==3?3:1);
        for(int h=0;h<8;h++)C[a][b][h]=ceildiv(u128(v[h])*H,scale);
    }
    // Cover the unchanged, pre-transport tau weights. Only the
    // secondary (3-adic) depth needs a nonincreasing upper envelope.
    for(int a=0;a<5;a++)for(int b=2;b>=0;b--)for(int h=0;h<8;h++)
        C[a][b][h]=max(C[a][b][h],C[a][b+1][h]);
    Volume R=C;
    for(int a=4;a>=0;a--)for(int b=3;b>=0;b--)for(int h=0;h<8;h++)
        R[a][b][h]=max({R[a][b][h],R[a+1][b][h],R[a][b+1][h]});
    for(int a=1;a<5;a++)for(int b=1;b<4;b++)for(int h=0;h<8;h++){
        u64 z=R[a-1][b][h]+R[a][b-1][h];
        R[a][b][h]=max(R[a][b][h],z-min(z,R[a-1][b-1][h]));
    }
    I128 sum=0,eps=0,all=0,allex=0;
    auto diff=[](const Volume&v,int a,int b,int h){
        return (int64_t)v[a][b][h]+(int64_t)v[a+1][b+1][h]-(int64_t)v[a+1][b][h]-(int64_t)v[a][b+1][h];
    };
    for(int h=0;h<8;h++){
        I128 s=0,r=0,se=0,re=0;
        u64 f[12]={},g[12]={};
        for(int a=0;a<5;a++)for(int b=0;b<4;b++){
            auto &z=q160[a][b][h];
            int64_t x=diff(C,a,b,h),y=diff(R,a,b,h);
            assert(y>=0);
            s+=I128(x)*(x<0?z.lower:z.upper);
            r+=I128(y)*z.upper;
            se=max(se,I128(x)*z.err);re=max(re,I128(y)*z.err);
            if(rate[z.ir]){
                int q=z.ir/8;
                if(x>0)f[q]=max(f[q],(u64(x)*6+z.prob-1)/z.prob);
                g[q]=max(g[q],(u64(y)*6+z.prob-1)/z.prob);
            }
        }
        I128 sf=0,rg=0;
        for(int j=0;j<12;j++){
            sf+=I128(f[j])*rate[j*8+h];rg+=I128(g[j])*rate[j*8+h];
        }
        sum+=min(s,r)+min(sf,rg);eps=max(eps,s<=r?se:re);
        all+=r+min(sf,rg);allex=max(allex,re);
    }
    auto val=min(sum+eps,all+allex);
    assert(val>=0&&u128(val)<u128(H)*S*8);
    return ceildiv(u128(val),S);
}
