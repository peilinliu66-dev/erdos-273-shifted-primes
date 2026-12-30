// Fixed support {5,7}. For the marked groups all labels are actual
// divisors of 55440, and have multiplicity one. See E273-双轴混合扣减.md.
namespace fold {
static vector<int> choice,other;
static Volume C;
static int countAt[144];
static u64 raw[144],high[144],unit[144],small[144];
static int cap=5;
inline u64 remain(u64 cost,u64 width){
    if(!width||cost>=width)return 0;
    return fast::Q-(u128(cost)*fast::Q)/width;
}
void setup(){
    choice.clear();other.clear();
    for(int j=k;j<m;j++){
        auto &g=groups[j];
        if(g.mask==12&&drops(g)==12&&g.hi==S&&g.lo==S&&g.addr-12*55440==35*g.d){
            assert(144%g.d==0 && g.d%2==0);
            choice.push_back(j);
        }
        if(!(g.mask&12))other.push_back(j);
    }
    if(choice.size()>size_t(cap))choice.resize(cap);
    for(int i=0;i<n;i++){
        u64 a=surv[2][i],b=surv[3][i];
        u64 x=S/depcount[i],y=S/rowcount[i];
        raw[i]=upper(a,b);
        high[i]=upper(max(a,x)-x,max(b,y)-y);
        unit[i]=S/(depcount[i]*rowcount[i]);
        if(depcount[i]==1||rowcount[i]==1)unit[i]=0;
        countAt[i]=0;
    }
    for(int a=0;a<5;a++)for(int b=0;b<4;b++){
        int t=4*a+b;
        fast::Eight v{};
        for(int j=0;j<fast::D[t];j++)for(int h=2;h<8;h++)
            v[h]=max(v[h],fast::bins[t][j][h]);
        u64 scale=fast::L*(a==4?2:1)*(b==3?3:1);
        for(int h=2;h<8;h++)C[a][b][h]=ceildiv(u128(v[h])*H,scale);
    }
}
u64 highcost(){
    u64 mult[144];
    for(int i=0;i<n;i++)mult[i]=remain(unit[i]*countAt[i],high[i]);
    for(int a=0;a<5;a++)for(int b=0;b<4;b++){
        int t=4*a+b;
        u64 bins[144][2]={},v[2]={};
        for(int i=0;i<n;i++){
            auto&dest=bins[fast::address[t][i]];
            auto &cur=fast::value[t][i];
            for(int h=0;h<2;h++){
                dest[h]+=fast::mul(cur[h],mult[i]);
                v[h]=max(v[h],dest[h]);
            }
        }
        u64 scale=fast::L*(a==4?2:1)*(b==3?3:1);
        for(int h=0;h<2;h++)C[a][b][h]=ceildiv(u128(v[h])*H,scale);
    }
    return fee160(C);
}
u64 save(){
   for(int i=0;i<n;i++)small[i]=remain(unit[i]*countAt[i],raw[i]);
   u64 answer=0;
   for(int j:other){
        auto &g=groups[j];
        u64 v[144]={},z=0;
        for(int i=0;i<n;i++){
            u64 b=cur[actualmask(g,i)][i],dv=u64(g.den[i])<<24;
            auto &a=v[g.bin[i]];
            a+=(u128(b)*small[i]+dv-1)/dv;
            z=max(z,a);
        }
        u64 bill=upper(z,g.hi),prev=current(j);
        assert(bill<=prev);
        answer+=prev-bill;
   }
   return answer;
}
bool next(int f,int levels,u64 low,u64 hi){
    if(f>=levels)return false;
    int j=choice[f];auto&g=groups[j];
    u64 prev=current(j);
    if(!prev)return next(f+1,levels,low,hi);
    vector<pair<u64,int>> visit;
    for(int v=0;v<g.d;v++){
        u64 bill=upper(g.cost[v],g.hi);
        if(low+hi<=limit+(prev-bill))continue;
        visit.push_back({bill,v});
    }
    sort(visit.rbegin(),visit.rend());
    for(auto [bill,v]:visit){
        u64 l=low-prev+bill;
        for(int i=0;i<n;i++)countAt[i]+=g.bin[i]==v;
        u64 a=min(hi,highcost());
        bool ok=l+a<=limit || l+a<=limit+save() || next(f+1,levels,l,a);
        for(int i=0;i<n;i++)countAt[i]-=g.bin[i]==v;
        if(!ok)return false;
    }
    return true;
}
bool test(int d,u64 miss,u64 low,u64 hi){
    if(d<3||miss>H/330)return false;
    if(d<dep && miss>H/1000 && (d%3))return false;
    setup();
    if(choice.empty())return false;
    if(!next(0,min<int>(int(choice.size()),d>=dep?cap:d<14?2:3),low,hi))return false;
    minimum=0;return true;
}
}
