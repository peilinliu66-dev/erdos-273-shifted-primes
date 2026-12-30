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
    u64 k[3][2];
    for(int p=0;p<3;p++){
        k[p][0]=max(pl[p][i],f[p+2])-pl[p][i];k[p][1]=pr[p][i];
    }
    u64 x2[3]={f[0],max(Q,2*f[0])-Q,Q};
    u64 x3[3]={f[1],(max(Q,3*f[1])-Q+1)/2,Q};
    Eight u[3][3];
    for(int a=0;a<2;a++)for(int b=0;b<2;b++){
        u64 base=mul(mul(lbase[i],k[0][a]),k[1][b]);
        for(int c=0;c<2;c++){
            int h=a*4+b*2+c;u64 initmass=mul(base,k[2][c]);
            for(int d=0;d<3;d++){
                u64 v=mul(initmass,x2[d]);
                for(int e=0;e<3;e++)u[d][e][h]=mul(v,x3[e]);
            }
        }
    }
    for(int a=0;a<5;a++)for(int b=0;b<4;b++){
        int t=a*4+b;
        auto &branch=bins[t][address[t][i]],&last=value[t][i],&amount=u[max(0,a-2)][max(0,b-1)];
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
u64 pooled(){
    Dense bank[4]{};
    for(int a=0;a<5;a++)for(int b=0;b<4;b++){
        int t=a*4+b;fast::Eight v{};
        for(int j=0;j<fast::D[t];j++)for(int h=0;h<8;h++)v[h]=max(v[h],fast::bins[t][j][h]);
        for(auto &z:v)z=u64(((u128)z*H+fast::L-1)>>38);
        int sat=(a>=3)+2*(b>=2),specific=(a==4)+2*(b==3);
        for(int j=0;j<4;j++)if((j&sat)==specific)bank[j][min(a,3)][min(b,2)]=v;
    }

// Joint prices for adaptive early and fixed late stages. Each table
// has 4x96 entries for the 2-adic and 3-adic first extra rank flags.
    // C is an upper bound on each cylinder, before differencing.
    I128 vals[2][4][96];
    for(int j=0;j<4;j++){
        Dense &C=bank[j];
        Dense R=C;
        for(int a=3;a>=0;a--)for(int b=2;b>=0;b--)for(int h=0;h<8;h++)
            R[a][b][h]=max({R[a][b][h],R[a+1][b][h],R[a][b+1][h]});
        for(int a=1;a<4;a++)for(int b=1;b<3;b++)for(int h=0;h<8;h++){
            u64 z=R[a-1][b][h]+R[a][b-1][h];
            R[a][b][h]=max(R[a][b][h],z-min(z,R[a-1][b-1][h]));
        }
        for(int i=0;i<96;i++){
            int h=i%8,b=i/8%3,a=i/24;
            auto diff=[&](const Dense& v){
                return I128(v[a][b][h])+v[a+1][b+1][h]-v[a+1][b][h]-v[a][b+1][h];
            };
            vals[0][j][i]=diff(C);vals[1][j][i]=diff(R);
            assert(vals[1][j][i]>=0);
        }
    }
    I128 total=0,extra=0,all=0,marge=0;
    for(int h=0;h<8;h++){
        I128 a0=0,a1=0,e0=0,e1=0;
        for(int i=h;i<96;i+=8){
            I128 v=0,y=0;
            for(int j=0;j<4;j++){
                int k=96*j+i;
                u64 upper=tables[0].fee[k],lower=loearly[k];
                a0+=vals[0][j][i]*(vals[0][j][i]<0?lower:upper);
                a1+=vals[1][j][i]*upper;
                v=max(v,vals[0][j][i]);y=max(y,vals[1][j][i]);
            }
            e0=max(e0,v*err[i]);e1=max(e1,y*err[i]);
            // Late mass not yet split into masks. Give each cell its
            // worst coefficient. Unsaturated dimensions are averaged.
            if(rate[i]){
                int sat=(i>=72)+2*(i/8%3==2);
                auto common=[&](int z){
                   I128 mx=0;
                   for(int p=0;p<4;p++)if((p&sat)==p){
                       I128 t=0;
                       for(int a=0;a<4;a++)t+=max(I128(0),vals[z][(a&~sat)|p][i])*(a<2?2:1);
                       mx=max(mx,t);
                   }
                   return (mx+5)/6;
                };
                a0+=common(0)*rate[i];a1+=common(1)*rate[i];
            }
        }
        total+=min(a0,a1);
        extra=max(extra,a0<=a1?e0:e1);
        all+=a1;marge=max(marge,e1);
    }
    I128 upper=min(total+extra,all+marge);
    assert(upper>=0&&u128(upper)<u128(H)*S*8);
    return ceildiv(u128(upper),S);
}
