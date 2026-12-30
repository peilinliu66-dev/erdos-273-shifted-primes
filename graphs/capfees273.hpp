// Width policies for axes 7 and 11. All bounds rounded outwards.
// Rebuild costs before the first projection. Rates are indexed only
// for mixed groups, whose positions never change during a DFS.
extern int dynamic_order;
namespace cap {
constexpr int unit=64,bit=21;
struct Policy{int n[5],q[5],mult;u64 lower[5];};
static Policy pol[144][4];
static int np[144];
static u64 rates[1540][144];
struct Lead {int label,end,trigger,pre;};
constexpr Lead leaders[]={
 {70,3,2,0},{378,3,1,4},{672,3,0,6},
 {330,4,2,0},{462,4,3,4},{352,4,0,12},{2376,4,1,13}};
inline u64 cost(int j,int i,u64 amount){
    if(j<k){const int d=groups[j].den[i];return (amount+d-1)/d;}
    return upper(amount,rates[j][i]);
}
void encode(){
    static const int p=getenv("CAPRULE")?atoi(getenv("CAPRULE")):3;
    for(int i=0;i<n;i++){
        u64 c=(p==0?0:p>=1&&p<=3?(64U<<(7*(p-1))):p==4?(16U+16U*128+16U*16384):p==5?32U*16384: (u64)p);
        assert(c<(1u<<bit));
        w[i]=(w[i]>>bit<<bit)+c;
        if(!w[i])w[i]=1U<<bit;
    }
}
// Upper estimate for every deletion on the axis in first digit units.
u64 all[5];
void prepare(){
    fill_n(all,5,0ULL);
    for(int j=0;j<k;j++){
        auto &g=groups[j];int b=__builtin_ctz(g.mask);
        assert(g.mask==(1<<b));
        if(b>=3)assert(g.addr%(b==3?7:11)==0);
        all[b]+=g.hi;
    }
    for(int i=0;i<n;i++){
        int digits[5]={2,3,depcount[i],rowcount[i],colcount[i]};
        int picks[4]={unit};
        for(int f=1;f<4;f++)picks[0]-=picks[f]=(w[i]>>(7*(f-1)))&127;
        assert(picks[0]>=0);
        np[i]=0;
        for(int f=0;f<4;f++)if(picks[f]){
            auto &t=pol[i][np[i]++];
            t.mult=picks[f];
            for(int b=0;b<5;b++){
                int y=t.n[b]=t.q[b]=digits[b];t.lower[b]=0;
                if(b>=3 && (f&(1<<(b-3))) && y>=3 && all[b]<y*S
                    && (y*S-all[b])*(y-1)>=y*S){
                    t.q[b]=y-1;t.lower[b]=(y*S-all[b])/y;
                }
            }
        }
    }
}
// Generate the main charge and its union-bound corrections. When extra>=0,
// this copy is the correction for that one prior trigger.
inline u64 ratio(const Policy&t,int mask,int den,const Lead*l,int extra){
    u64 q=S;int v=den,c=1;
    for(int b=3;b<5;b++)if(mask>>b&1){v*=t.q[b];c*=t.n[b];}
    if(l){
        u64 rho=t.n[l->trigger]>1?t.lower[l->end]:0;
        if(extra<0)q=S-rho;
        else {q=rho;v*=t.q[extra];}
    }
    return (q*c+v-1)/v;
}
void rates_for(int j,const Lead*l=nullptr,int extra=-1){
    auto &g=groups[j];
    for(int i=0;i<n;i++){
        u64 val=0;
        for(int u=0;u<np[i];u++){
            auto&t=pol[i][u];
            val+=t.mult*ratio(t,g.mask&~(extra>=0?1<<extra:0),g.den[i],l,extra);
        }
        rates[j][i]=(val+unit-1)/unit;
        assert(rates[j][i]<=S);
    }
}
void install(){
    prepare();
    int orig=m;
    unsigned took=0;
    for(int j=k;j<orig;j++){
        const int mask=groups[j].mask,addr=groups[j].addr;
        rates_for(j);
        if((mask&28)!=(addr-1)/55440)continue;
        int fac=(1+(mask&1))*(1+(mask&2)),nom=((addr-1)%55440+1)*fac;
        for(auto &h:leaders)if(nom==h.label){
            assert(mask==((1<<h.end)|(1<<h.trigger)));
            assert(groups[j].d==gcd(144,nom));
            assert(groups[j].hi>=(S+fac-1)/fac);
            took++;
            groups[j].hi-=S/fac;groups[j].lo=0;
            for(int b=-1;b<5;b++)if(b<0||(h.pre>>b&1)){
                Group copy=groups[j];
                copy.hi=(S+fac-1)/fac;
                if(b>=0)copy.mask|=1<<b;
                // Retain the original drop bits only. A prior flag used by
                // an intersection correction no longer contributes r_b.
                groups.push_back(move(copy));assert(m<1540);
                rates_for(m++,&h,b);
            }
        }
    }
    assert(took==7&&m<=1500&&dynamic_order==2);
    cur.assign(32,w);
    for(int j=0;j<m;j++){
        auto &g=groups[j];
        fill(g.cost.begin(),g.cost.end(),0);
        for(int i=0;i<n;i++)g.cost[g.bin[i]]+=cost(j,i,w[i]);
        g.order.clear();
        for(int i=0;i<g.d;i++)if(g.cost[i])g.order.push_back({g.cost[i],i});
        sort(g.order.rbegin(),g.order.rend());
    }
}
}
