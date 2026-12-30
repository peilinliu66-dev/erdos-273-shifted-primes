// Width policies for axes 7 and 11. All bounds rounded outwards.
// Rebuild costs before the first projection. Rates are indexed only
// for mixed groups, whose positions never change during a DFS.
extern int dynamic_order;
namespace cap {
constexpr int unit=64,bit=34,F=9;
struct Policy{int n[5],q[5],q0[5],mult;u64 lower[5];};
static Policy pol[144][F];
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
inline u64 choose(int n,int r){
    if(n<r)return 0;
    u64 v=1;for(int i=1;i<=r;i++)v=v*(n+1-i)/i;return v;
}
using Counts=array<int,F>;
inline u64 encode(const Counts&p){
    u64 c=0;int s=-1;
    for(int j=0;j<F-1;j++){s+=p[j]+1;c+=choose(s,j+1);}
    assert(c<(1ULL<<bit));return c;
}
inline Counts decode(u64 c){
    assert(c<choose(unit+F-1,F-1));
    Counts p;int right=unit+F-1;
    for(int j=F-1;j>0;j--){
       int a=right-1;
       while(choose(a,j)>c)--a;
       c-=choose(a,j);p[j]=right-1-a;right=a;
    }
    p[0]=right;
    assert(c==0&&accumulate(p.begin(),p.end(),0)==unit);return p;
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
        auto picks=decode(w[i]&((1ULL<<bit)-1));
        np[i]=0;
        for(int f=0;f<F;f++)if(picks[f]){
            auto &t=pol[i][np[i]++];
            t.mult=picks[f];
            for(int b=0;b<5;b++){
                int y=t.n[b]=t.q[b]=t.q0[b]=digits[b];t.lower[b]=0;
                int a=b==3?f%3:f/3;
                if(b>=3 && a && y>=3 && all[b]<y*S
                    && (y*S-all[b])*(y-1)>=y*S){
                    t.q[b]=y-1;if(a==1)t.q0[b]=y-1;t.lower[b]=(y*S-all[b])/y;
                }
            }
        }
    }
}
// Generate the main charge and its union-bound corrections. When extra>=0,
// this copy is the correction for that one prior trigger.
inline u64 ratio(const Policy&t,int mask,int den,const Lead*l,int extra){
    const int *d=(mask&4)?t.q:t.q0;
    u64 q=S;int v=den,c=1;
    for(int b=3;b<5;b++)if(mask>>b&1){v*=d[b];c*=t.n[b];}
    if(extra==-2){
        if((mask&4)||!(mask&24))return 0;
        int w=den;
        for(int b=3;b<5;b++)if(mask>>b&1)w*=t.q[b];
        assert(v>=w);
        if(v==w)return 0;
        return u64((u128(S)*c*(v-w)+u128(v)*w*t.n[2]-1)/(u128(v)*w*t.n[2]));
    }
    if(l){
        u64 rho=t.n[l->trigger]>1 && d[l->end]<t.n[l->end]?t.lower[l->end]:0;
        if(extra<0)q=S-rho;
        else {q=rho;v*=d[extra];}
    }
    return (q*c+v-1)/v;
}
void rates_for(int j,const Lead*l=nullptr,int extra=-1){
    auto &g=groups[j];
    for(int i=0;i<n;i++){
        u64 val=0;
        for(int u=0;u<np[i];u++){
            auto&t=pol[i][u];
            val+=t.mult*ratio(t,g.mask&~(extra==-2?4:extra>=0?1<<extra:0),g.den[i],l,extra);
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
        if(!(mask&4)&&(mask&24)){
            Group copy=groups[j];copy.mask|=4;
            groups.push_back(move(copy));assert(m<1540);
            rates_for(m,nullptr,-2);
            if(*max_element(rates[m],rates[m]+n)>0)m++;
            else groups.pop_back();
        }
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
