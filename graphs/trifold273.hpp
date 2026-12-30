// Mark labels in the three coordinate pairs among {5,7,11}.
// At most 1/2,1/4,1/4 of the single-bit reference mass is debited.
namespace three {
static int A[24],e[24],mark[3][144],cap=9;
static vector<int> other;
static int otherBit[1500];
static Volume C;
static u64 countAt[4][144],unit[4][144],rl[3][144],zl[3][144],p0[4][144],p1[4][144],sl[4][144],fac[4][144];
static constexpr int HBIT[4]={0,1,2,4};
inline u64 remain(u64 cost,u64 width){
    if(!width||cost>=width)return 0;
    return fast::Q-(u128(cost)*fast::Q)/width;
}
int setup(){
    other.clear();
    vector<array<int,3>> jobs;
    for(int j=k;j<m;j++){
        auto &g=groups[j];
        int f=g.mask==12?1:g.mask==20?2:g.mask==24?3:g.mask==28?0:-1;
        if(f!=-1&&drops(g)==g.mask&&g.hi==S&&g.lo==S){
            int q=g.addr-g.mask*55440;
            assert(144%g.d==0 && g.d%2==0&&q==g.d*(f==1?35:f==2?55:f==3?77:385));
            jobs.push_back({q,j,f});
        }
        int a=(g.mask>>2);
        if(!(a&(a-1))){
            other.push_back(j);
            otherBit[j]=a==0?0:a==1?3:a==2?2:1;
        }
    }
    // Prefer labels with large weight at this pure prefix.
    sort(jobs.begin(),jobs.end(),[](auto&a,auto&b){
        u64 u=current(a[1]),v=current(b[1]);
        return u!=v?u>v:a[0]<b[0];});
    int levels=min<int>(int(jobs.size()),cap);
    for(int i=0;i<levels;i++){A[i]=jobs[i][1];e[i]=jobs[i][2];}
    for(int i=0;i<n;i++){
        int y[3]={colcount[i],rowcount[i],depcount[i]};
        for(int j=0;j<3;j++){
            u64 a=surv[4-j][i],b=S/y[j];
            rl[j][i]=a;zl[j][i]=max(a,b)-b;
        }
        int size=y[0]*y[1]*y[2];
        for(int s=0;s<4;s++){
            u64 a=S,b=S;int d=size;
            if(s)d/=y[s-1];
            for(int j=0;j<3;j++)if(j+1!=s){
                if(y[j]==1)d=0;
                a=upper(a,rl[j][i]);b=upper(b,zl[j][i]);
            }
            unit[s][i]=d?S/d:0;
            countAt[s][i]=0;p0[s][i]=a;p1[s][i]=b;
        }
    }
    for(int a=0;a<5;a++)for(int b=0;b<4;b++){
        int t=4*a+b;
        fast::Eight v{};
        for(int j=0;j<fast::D[t];j++)for(int h:{3,5,6,7})
            v[h]=max(v[h],fast::bins[t][j][h]);
        u64 scale=fast::L*(a==4?2:1)*(b==3?3:1);
        for(int h:{3,5,6,7})C[a][b][h]=ceildiv(u128(v[h])*H,scale);
    }
    return levels;
}
u64 hi(){
    for(int i=0;i<n;i++){
        u64 L=countAt[0][i]*unit[0][i];
        for(int s=1;s<4;s++){
            u64 t=countAt[s][i]*unit[s][i];
            u64 b=S/(s==1?colcount[i]:s==2?rowcount[i]:depcount[i]);
            u64 z0=rl[s-1][i],z1=max(z0,b+1)-(b+1);
            L+=(u128(t)*z1)/S;
            fac[s][i]=max(fast::Q-fast::Q/(s==1?2:4),remain(t,p1[s][i]));
        }
        fac[0][i]=remain(L,p1[0][i]);
    }
    for(int a=0;a<5;a++)for(int b=0;b<4;b++){
        int t=4*a+b;
        u64 bins[144][4]={},v[4]={};
        for(int i=0;i<n;i++){
            auto&dest=bins[fast::address[t][i]];
            auto &cur=fast::value[t][i];
            for(int s=0;s<4;s++){
                dest[s]+=fast::mul(cur[HBIT[s]],fac[s][i]);
                v[s]=max(v[s],dest[s]);
            }
        }
        u64 scale=fast::L*(a==4?2:1)*(b==3?3:1);
        for(int s=0;s<4;s++)C[a][b][HBIT[s]]=ceildiv(u128(v[s])*H,scale);
    }
    return fee160(C);
}
u64 save(){
   for(int i=0;i<n;i++){
        u64 L=countAt[0][i]*unit[0][i];
        for(int s=1;s<4;s++){
            u64 t=countAt[s][i]*unit[s][i];
            L+=(u128(t)*rl[s-1][i])/S;
            sl[s][i]=remain(t,p0[s][i]);
        }
        sl[0][i]=remain(L,p0[0][i]);
   }
   u64 answer=0;
   for(int j:other){
        auto &g=groups[j];auto *f=sl[otherBit[j]];
        u64 v[144]={},z=0;
        for(int i=0;i<n;i++){
            u64 b=cur[actualmask(g,i)][i],dv=u64(g.den[i])<<24;
            auto &a=v[g.bin[i]];
            a+=(u128(b)*f[i]+dv-1)/dv;
            z=max(z,a);
        }
        u64 bill=upper(z,g.hi),prev=current(j);
        assert(bill<=prev);
        answer+=prev-bill;
   }
   return answer;
}
static int queries,maximum;
bool next(int f,int levels,u64 low,u64 high,u64 gain){
    if(f>=levels||queries>=maximum)return false;
    int j=A[f];auto&g=groups[j];
    u64 prev=current(j);
    if(!prev)return next(f+1,levels,low,high,gain);
    vector<pair<u64,int>> visit;
    for(int v=0;v<g.d;v++){
        u64 bill=upper(g.cost[v],g.hi);
        if(low+high<=limit+(prev-bill)+gain)continue;
        visit.push_back({bill,v});
    }
    sort(visit.rbegin(),visit.rend());
    auto *c=countAt[e[f]];
    for(auto [bill,v]:visit){
        if(queries>=maximum)return false;
        ++queries;
        u64 l=low-prev+bill;
        for(int i=0;i<n;i++)c[i]+=g.bin[i]==v;
        u64 a=min(high,hi());
        u64 s=0;
        bool ok=l+a<=limit+gain || l+a<=limit+(s=save()) || next(f+1,levels,l,a,s);
        for(int i=0;i<n;i++)c[i]-=g.bin[i]==v;
        if(!ok)return false;
    }
    return true;
}
bool test(int d,u64 miss,u64 low,u64 high){
    if(d<3||miss>H/260)return false;
    if(d<dep && (d%3) && miss>H/1350)return false;
    int use=setup();
    if(!use)return false;
    queries=0;maximum=d>=dep?260:16;
    if(!next(0,min<int>(use,d>=dep?cap:d<15?2:4),low,high,0))return false;
    minimum=0;return true;
}
}
