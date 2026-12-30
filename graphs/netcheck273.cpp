#define FULL_DEPTH
// Integer replay for projected 144-address product tests.
// Only the order of the search can depend on floating-point values.
#define FRONT_AS_LIB
#include "mixbranch273.hpp"
namespace proof {
using Q=array<u64,384>;
using Cell=array<u64,96>;
inline u64 ceildiv(u128 a,u64 b){
    u128 q=(a+b-1)/b;
    assert(q<=numeric_limits<u64>::max());
    return (u64)q;
}
void formexact(Q*W,int code,int offset){
#ifdef FULL_DEPTH
    static u64 C[2][5][4][8],mass[4][144][8],bins[144][8];
    for(int z=0;z<n;z++){
        u64 Y[3]={u64(depcount[z]),u64(rowcount[z]),u64(colcount[z])};
        u64 q[3];
        for(int p=0;p<3;p++)q[p]=max(S,Y[p]*surv[2+p][z])-S;
        u64 p2=(code&1)?S:max(S,2*surv[0][z])-S;
        u64 p3=(code&2)?2*S:max(S,3*surv[1][z])-S;
        for(int h=0;h<8;h++){
            u64 a=w[z];
            for(int p=0;p<3;p++)a=ceildiv((u128)a*((h&(4>>p))?S:q[p]),S*Y[p]);
            for(int sat=0;sat<4;sat++){
                u64 b=ceildiv((u128)a*((sat&1)?p2:surv[0][z]),S);
                mass[sat][z][h]=ceildiv((u128)b*((sat&2)?p3:2*surv[1][z]),2*S);
            }
        }
    }
    for(int a=3;a>=0;a--)for(int b=2;b>=0;b--){
        int d=(2<<a)*(b==0?1:b==1?3:9),sat=(a==3)+2*(b==2);
        memset(bins,0,d*8*sizeof(u64));
        for(int z=0;z<n;z++){
            int r=x[z]%d;
            for(int h=0;h<8;h++)bins[r][h]+=mass[sat][z][h];
        }
        for(int s=0;s<2;s++)for(int h=0;h<8;h++){
            u64 v=max(C[s][a+1][b][h],C[s][a][b+1][h]);
            for(int j=s;j<d;j+=2)v=max(v,bins[j][h]);
            C[s][a][b][h]=v;
        }
    }
    for(int a=1;a<4;a++)for(int b=1;b<3;b++)for(int s=0;s<2;s++)for(int h=0;h<8;h++){
        auto &v=C[s][a][b][h];
        u64 old=C[s][a-1][b][h]+C[s][a][b-1][h];
        v=max(v,old-min(old,C[s][a-1][b-1][h]));
        assert(v<=C[s][a-1][b][h]&&v<=C[s][a][b-1][h]);
    }
#else
    static u64 C[2][5][4][8],mass[144][8],bins[144][8];
    for(int z=0;z<n;z++){
        u64 f=w[z];
        if(!(code&1))f=ceildiv((u128)f*(max(S,2*surv[0][z])-S),S);
        if(!(code&2))f=ceildiv((u128)f*(max(S,3*surv[1][z])-S),2*S);
        u64 Y[3]={u64(depcount[z]),u64(rowcount[z]),u64(colcount[z])};
        u64 q[3];
        for(int p=0;p<3;p++)q[p]=max(S,Y[p]*surv[2+p][z])-S;
        for(int h=0;h<8;h++){
            u64 a=f;
            for(int p=0;p<3;p++){
                u64 v=(h&(4>>p))?S:q[p];
                a=ceildiv((u128)a*v,S*Y[p]);
            }
            mass[z][h]=a;
        }
    }
    for(int a=0;a<4;a++)for(int b=0;b<3;b++){
        int d=(2<<a)*(b==0?1:b==1?3:9);
        memset(bins,0,d*8*sizeof(u64));
        for(int z=0;z<n;z++){
            int t=x[z]%d;
            for(int h=0;h<8;h++)bins[t][h]+=mass[z][h];
        }
        for(int s=0;s<2;s++)for(int h=0;h<8;h++){
            u64 u=0;
            for(int j=s;j<d;j+=2)u=max(u,bins[j][h]);
            if(a&&b){
                u64 v=C[s][a-1][b][h]+C[s][a][b-1][h];
                u=max(u,v-min(v,C[s][a-1][b-1][h]));
            }
            if(a)assert(u<=C[s][a-1][b][h]);
            if(b)assert(u<=C[s][a][b-1][h]);
            C[s][a][b][h]=u;
        }
    }
#endif
    for(int s=0;s<2;s++)for(int i=0;i<96;i++){
        int h=i%8,b=i/8%3,a=i/24;
        u64 k=C[s][a][b][h]+C[s][a+1][b+1][h];
        u64 l=C[s][a+1][b][h]+C[s][a][b+1][h];
        assert(k>=l);
        W[s][offset+i]=k-l;
    }
}
Cell rate,err;
#include "lateproof.hpp"
u128 remainderprice(Q*W){
    long long z[96];
    u128 val=0,extra=0;
    for(int i=0;i<96;i++){
        u64 x=max(W[0][i],W[1][i]);
        val+=(u128)x*rate[i];
        extra=max(extra,(u128)x*err[i]);
        z[i]=(long long)W[0][i]-(long long)W[1][i];
    }
    for(int i:lower_order)if(z[i])
      for(int j:upper_targets[i])if((z[i]<0&&z[j]>0)||(z[i]>0&&z[j]<0)){
        long long u=min(abs(z[i]),abs(z[j]));
        assert(val>=(u128)u*rate[i]);
        val-=(u128)u*rate[i];
        if(z[i]<0)u=-u;
        z[i]-=u;z[j]+=u;
        if(!z[i])break;
      }
    return val+extra;
}
struct Matrix{
    Q fee;
    int parts;
    struct Cut{int i,j;u64 a,b;};
    struct Pair{int i;u64 c;};
    struct Bucket{int a,m,b;};
    vector<Cut> cuts;
    vector<Pair> coeff;
    vector<Bucket> groups;
    void read(const char*file,bool first){
        ifstream f(file);
        int nc,ng;f>>parts>>nc>>ng;
        assert(f&&(parts==1||parts==4));
        for(auto *p:{&err,&rate})for(auto &x:*p){
           u64 v;f>>v;assert(first||x==v);x=v;assert(x<H);
        }
        for(int i=0;i<parts*96;i++){f>>fee[i];assert(fee[i]<H);}
        cuts.resize(nc);
        for(auto &c:cuts){f>>c.i>>c.j>>c.a>>c.b;assert(c.i>=0&&c.i<parts*96&&c.j>=0&&c.j<parts*96);}
        auto row=[&](){
            int n;f>>n;for(int h=0;h<n;h++){
                int i;u64 v;f>>i>>v;assert(i>=0&&i<parts*96);
                coeff.push_back({i,v});
            }
        };
        groups.resize(ng);
        for(auto &v:groups){v.a=coeff.size();row();v.m=coeff.size();row();v.b=coeff.size();}
        assert(f);
        u128 sums[2][384]={};
        for(auto &v:cuts){sums[0][v.i]+=v.a;sums[1][v.j]+=v.b;}
        for(auto &v:groups)for(int j=v.a;j<v.b;j++)sums[j>=v.m][coeff[j].i]+=coeff[j].c;
        for(int s=0;s<2;s++)for(int i=0;i<96*parts;i++)assert(sums[s][i]<=fee[i]);
    }
    u128 price(Q*W)const{
        u128 all=0,saved=0;
        for(int i=0;i<parts*96;i++)all+=(u128)fee[i]*(W[0][i]+W[1][i]);
        for(auto &c:cuts)saved+=min((u128)c.a*W[0][c.i],(u128)c.b*W[1][c.j]);
        for(auto &v:groups){
            u128 a=0,b=0;
            for(int h=v.a;h<v.m;h++)a+=(u128)coeff[h].c*W[0][coeff[h].i];
            for(int h=v.m;h<v.b;h++)b+=(u128)coeff[h].c*W[1][coeff[h].i];
            saved+=min(a,b);
        }
        assert(saved<=all);
        return all-saved;
    }
};
vector<Matrix> tables;
#include "paritable273.hpp"
bool use_joint=false;
u64 overprice(u64 low,u64 old){
    old=min(old,pooled());
    static const bool solo=getenv("POOLED_ONLY")!=nullptr;
    if(solo||low+old<=limit)return old;
    Q W[2],Y[2];bool full=false;
    formexact(W,3,0);
    u128 tail=remainderprice(W);
    for(const auto&tab:tables){
        if(tab.coeff.size()>350000&&old+low>limit+4*(H/1000))continue;
        if(tab.parts==4&&!full){
            for(int r=0;r<3;r++)formexact(Y,r,r*96);
            for(int s=0;s<2;s++)copy_n(W[s].begin(),96,Y[s].begin()+288);
            if(split.count)tail=min(tail,split.bound(W,Y));
            full=true;
        }
        auto price=tab.price(tab.parts==4?Y:W)+tail;
        if(price<=(u128)S*old)old=ceildiv(price,S);
        if(low+old<=limit)return old;
    }
    return old;
}
u64 minimum;
long long tried;
#include "slopebill273.hpp"
#include "bridgebill273.hpp"
bool gate(int d,u64 total,u64 hi){
    nodes++;
    u128 bound=total;for(int j=d;j<m;j++)bound+=current(j);
    assert(bound<H);
    u64 low=(u64)bound;
    if(low+hi>limit&&(!d||(d>=first&&(d-first)%step==0)||d==dep)){
        ncalc++;hi=overprice(low,hi);
    }
    if(low+hi<=limit){minimum=min(minimum,limit-low-hi);return true;}
    u64 miss=low+hi-limit;
    if(miss<4*(H/1000)&&d<min(k,19)){
       auto saved=edgesave(d);
       if(miss<=saved){minimum=min(minimum,saved-miss);return true;}
    }
    if(miss<H/120&&(parbill::test(low)||bridge::test(low))){minimum=0;return true;}
    if(d>=dep||nodes>=tried){
       first=d;final_loss=double(miss)/H;return false;
    }
    OrderGuard choose(d,pick_next(d,double(miss)/H));
    auto &g=groups[d];u64 pre=current(d);
    vector<pair<u64,int>> options;
    for(auto p:g.order){
       int a=p.second;
       u64 c=upper(g.cost[a],g.hi);
       if(low+hi-pre+c>limit)options.push_back({c,a});
       else minimum=min(minimum,limit-(low+hi-pre+c));
    }
    sort(options.rbegin(),options.rend());
    vector<Remap> save;
    for(auto [v,a]:options){
        if(smaller[g.d][a]&symmetry)continue;
        AnchorSym anchor(g.d,a);
        solution[d]=a;
        applygroup(d,a,save);fast::change(save);
        if(!gate(d+1,total+v,hi))return false;
        applygroup(d,a,save,true);fast::change(save);
    }
    return true;
}
}
int main(int argc,char**argv){
 using namespace proof;
 ios::sync_with_stdio(false);
 start=(double)clock()/CLOCKS_PER_SEC;
 assert(argc>=3);
 tried=atoll(argv[1]);
 for(int i=2;i<argc;i++){tables.emplace_back();tables.back().read(argv[i],i==2);}
 load160();
 if(auto p=getenv("LATE_MODEL"))split.read(p);
 for(int i=0;i<96;i++)rem[i]=rate[i];
 init_transport();
 int cases,id,passed=0;u64 smooth;
 cin>>cases>>smooth;assert(cin&&smooth<S);
 long long sum=0,prices=0;u64 least=H;
 for(int k0=0;k0<cases;k0++){
    cin>>id>>dynamic_order>>dep>>first>>step;
    loadrow();
    symmetries(false);
    assert(cin&&n<=144&&n>0&&step>0&&m<=1500&&k>0);
    u128 gross=0;u64 maxweight=0;
    for(int j=0;j<n;j++){
        assert(w[j]>0&&x[j]<144&&x[j]>=0);
        assert(depcount[j]>=1&&depcount[j]<=5&&rowcount[j]>=1&&rowcount[j]<=7&&colcount[j]>=1&&colcount[j]<=11);
        gross+=w[j];maxweight=max(maxweight,ceildiv(w[j],depcount[j]*rowcount[j]*colcount[j]));
    }
    assert(gross<H/2&&gross>1);
    u64 tail=ceildiv((u128)maxweight*smooth,S);
    assert(gross>tail+1);limit=(u64)gross-tail-1;
    minimum=H;nodes=0;ncalc=0;
    fast::begin();bool done=gate(0,0,H);
    sum+=nodes;prices+=ncalc;
    if(done){passed++;least=min(least,minimum);}
    cout<<id<<" "<<done<<" "<<nodes<<" "<<ncalc<<" "<<(done?minimum:0);
    if(!done){
        cout<<" missing "<<final_loss<<" stage "<<first;
        for(int j=0;j<first;j++)cout<<" "<<active_ids[j]<<":"<<solution[j];
    }
    cout<<endl;
 }
 assert(!(cin>>id));
 cout<<"REPLAY "<<passed<<" of "<<cases<<" nodes "<<sum<<" prices "<<prices<<" least_slack_e18 "<<least<<" seconds "<<elapsed()<<"\n";
}
