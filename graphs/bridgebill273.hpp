// Whole-pool pricing of the late part, q-wise binary costs in the early part.
// Only the final certificate uses this routine. No floating decisions below.
namespace bridge {
constexpr int hub=6, K=64, COUNT=21, M=160;
constexpr u64 unit=1ull<<26, base=6*fast::L;
alignas(64) static unsigned mark[COUNT][M][K],pairing[COUNT][M][hub*K],total[M][24];
static u64 early[M],late[M],lower[M],error[M];
static bool active=false;
static void load(){
    const char *model=getenv("LOW_MODEL");assert(model);
    string path(model);auto slash=path.find_last_of('/');
    path=slash==string::npos?"":path.substr(0,slash+1);
    ifstream f(path+"bridge273.tbl"),g(path+"bridge273.fee");
    int n,h;u64 top;f>>n>>top>>h;
    assert(f&&n==K&&h==hub&&top==2000000000);
    u64 gross=0;
    for(int i=0;i<M;i++){
        g>>early[i]>>late[i]>>lower[i]>>error[i];
        assert(g&&early[i]+late[i]<=300*S&&lower[i]<=late[i]&&error[i]<100*S);
        u64 part=0;
        for(int q=0;q<COUNT;q++){
            u64 a=0;
            for(auto&v:mark[q][i]){f>>v;assert(f&&v<=unit);a+=v;}
            assert(a<1ull<<32);total[i][q]=a;part+=a;
        }
        assert(u128(part)*S<=u128(unit)*early[i]);
        gross+=part;
    }
    for(int q=0;q<COUNT;q++)for(int i=0;i<M;i++)for(int j=0;j<hub*K;j++){
        auto &x=pairing[q][i][j];
        f>>x;assert(f&&x<=unit&&(j%K>j/K||!x));gross+=x;
    }
    assert(gross<(1ull<<36));active=true;
}
struct Pool{
    int n=0,c[M];unsigned m[M];
    void push(int i,u64 z){
        if(z>=base/unit){assert(z<2*base);c[n]=i;m[n++]=unsigned(z/(base/unit));}
    }
    template<int N>
    inline void sum(u64 * __restrict__ a,const unsigned tab[][N])const{
        for(int i=0;i<n;i++){
            unsigned u=m[i];
            const unsigned * __restrict__ b=tab[c[i]];
            for(int j=0;j<N;j++)a[j]+=u64(u)*b[j];
        }
    }
};
inline u64 vertex(int q,const Pool P[3],u64 best){
    alignas(64) u64 a[2][K]{},f[hub][K]{};
    for(int s=0;s<2;s++)P[s].sum<K>(a[s],mark[q]);
    u64 small=0;
    for(int i=0;i<K;i++)small+=min(a[0][i],a[1][i]);
    if(best==small)return small;
    alignas(64) u64 arcs[hub*K]{};
    P[2].sum<hub*K>(arcs,pairing[q]);
    // Both constant assignments were priced before this call.
    // Enumerate assignments on the six small labels. All other vertices are independent.
    alignas(64) u64 price[2][K];
    for(int i=0;i<hub;i++)for(int j=0;j<K;j++)f[i][j]=arcs[i*K+j];
    for(int j=0;j<K;j++){
        price[0][j]=a[0][j];price[1][j]=a[1][j];
        for(int i=0;i<hub;i++)price[1][j]+=f[i][j];
    }
    int mask=0;
    for(int t=0;t<(1<<hub);t++){
        if(t){
            int i=__builtin_ctz(t);
            int old=mask>>i&1;
            mask^=1<<i;
            for(int j=0;j<K;j++){
                price[old][j]+=f[i][j];
                price[1-old][j]-=f[i][j];
            }
        }
        u64 s=0;
        for(int i=0;i<hub;i++)s+=price[(mask>>i)&1][i];
        if(s>=best)continue;
        for(int i=hub;i<K;i++)s+=min(price[0][i],price[1][i]);
        best=min(best,s);
        if(best==small)return small;
    }
    return best;
}
bool prove(const Volume&C0,const Volume&C1,u64 low){
    if(low>limit)return false;
    if(!active)load();
    auto diff=[](const Volume&c,int a,int b,int h){
        return int64_t(c[a][b][h]+c[a+1][b+1][h])-int64_t(c[a+1][b][h]+c[a][b+1][h]);
    };
    Pool P[3];
    Volume upper{};
    I128 earlyfee=0,sides=0,pooled=0,e0=0,e1=0;
    for(int a=0;a<5;a++)for(int b=3;b>=0;b--)for(int h=0;h<8;h++)
        upper[a][b][h]=max({C0[a][b][h],C1[a][b][h],upper[a][b+1][h]});
    for(int a=0;a<5;a++)for(int b=0;b<4;b++)for(int h=0;h<8;h++){
        int i=32*a+8*b+h;
        u64 s=max<int64_t>(0,diff(C0,a,b,h)),t=max<int64_t>(0,diff(C1,a,b,h)),z=max(s,t);
        int64_t w=diff(upper,a,b,h);
        assert(z<2*base);
        earlyfee+=I128(z)*early[i];sides+=I128(z)*late[i];
        e0=max(e0,I128(z)*error[i]);
        pooled+=I128(w)*(w<0?lower[i]:late[i]);
        e1=max(e1,I128(w)*error[i]);
        if(s!=t)P[t>s].push(i,z-min(s,t));
        P[2].push(i,min(s,t));
    }
    assert(pooled+e1>=0);
    I128 price=earlyfee+min(sides+e0,pooled+e1);
    I128 debt=1000*price-I128(limit-low)*base;
    if(debt<=0)return true;
    // First reject requests above the charge for making each q monochromatic.
    alignas(64) u64 a[24]{},b[24]{};
    P[0].sum<24>(a,total);P[1].sum<24>(b,total);
    u64 hi=0;
    for(int q=0;q<COUNT;q++)hi+=min(a[q],b[q]);
    auto payable=[&](u64 v){
        // Round down v from 2^-52 fee units on the 10^-18 scale.
        return I128(u128(v)*H/(unit*unit))*base>=debt;
    };
    if(!payable(hi))return false;
    u64 st=0;
    for(int q=0;q<COUNT;q++){
        u64 cap=min(a[q],b[q]);
        if(!cap)continue;
        st+=vertex(q,P,cap);hi-=cap;
        if(payable(st))return true;
        if(!payable(st+hi))return false;
    }
    return false;
}
bool test(u64 low){
    Volume C[2]{};
    for(int a=0;a<5;a++)for(int b=0;b<4;b++){
        int t=4*a+b;
        u64 z=(a==4?1:2)*(b==3?1:3);
        for(int j=0;j<fast::D[t];j++){
            auto &v=C[j&1][a][b];
            for(int h=0;h<8;h++)v[h]=max(v[h],fast::bins[t][j][h]*z);
        }
    }
    return prove(C[0],C[1],low);
}
}
