// Integer lower bound for simultaneous parity losses. Input via graphs/verifyhinge273.py.
// C++17, relies on the same finite candidate predicate as the static early bound.
#define main old_early_bound_273
#include "additive/early_bound.cpp"
#undef main
#include <string>
using I=__int128_t;
constexpr u64 scale=1000000000000000ull;
struct Take {int order,a,b;u64 pay;};
static string number(I x){
 if(x<0)return "-"+number(-x);
 if(x<10)return string(1,'0'+int(x));
 return number(x/10)+char('0'+x%10);
}
inline int phi(int a,int b,int delta,int Y,int n,int i){
 if(a<b){swap(a,b);i=n-i;}
 int j=n-i;
 return min(min(100*Y,100000*j),min((100-b)*Y+b*i*1000,(100-b)*j*1000+b*delta));
}
struct Point {u64 v,mass;int parent,previous,cell;};
#include "ledger273.hpp"
#ifdef SHIFTQ_LAW
#include "shiftq273.hpp"
#endif
#ifdef MAKE_BANK
#include "bank273.hpp"
#define Bill273 Bank273
#endif
#ifdef FLAT_BANK
#define main old_ledger_273
#endif
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 u64 cap=stoull(argv[1]);
 int K=stoi(argv[2]),reps=stoi(argv[3]),top=stoi(argv[4]);
 Bill273 fee;fee.read(argv[5]);int mod=fee.g;
 cout<<setprecision(11);
 vector<u64> common,mixed;
 assert(0<K&&K<=64*WIDTH&&cap>=500000&&cap<=2000000000ull&&top>=5&&top<=25&&reps>=0);
 vector<Point> V={{2,0,-1,-1,0}};
 vector<int> left(26);
 vector<vector<int>> starts(26);
 vector<Mask> masks;vector<int> count,prev,idx;
 I debit=0,anchor=0,negative=0;
 for(int i=0;i<=25;i++){
    int q=pp[i],n=V.size();left[i]=n;
    if(i==5){
        for(auto &p:V){
            u64 u=p.v;
            int a=1,b=0;
            while(a<5 && u%(2<<a)==0)a++;
            while(b<3 && u%(b==0?3:b==1?9:27)==0)b++;
            int h=(u%5?0:4)+(u%7?0:2)+(u%11?0:1);
            int A[]={8,4,2,1,1},B[]={18,6,2,1};
            int den=A[a-1]*B[b]*(h&4?1:4)*(h&2?1:6)*(h&1?1:10);
            p.cell=32*(a-1)+8*b+h;
            p.mass=fl((u128)scale*16*6*55440,77*u*den);
            assert(p.mass<=scale);
        }
    }
    if(i>=(getenv("STARTQ")?atoi(getenv("STARTQ")):5)&&i<=top){
        assert(n<=10000000);int g=1000-th[i],delta=th[i]*q;
        vector<pair<u64,int>> small;
        masks.assign(n,Mask{});count.resize(n);prev.resize(n);idx.resize(n);
        u64 Q=q;
        while(Q<1000000)Q*=q;
        u64 div=(Q/q)*(q-1);
        common.resize(n);mixed.resize(n);fee.reset();


        for(int j=0;j<n;j++){
            const u64 d=V[j].v;
            u64 value=1;
            for(u64 power=q;power<=Q;power*=q){
                bool ok=good(power*d+1);if(!ok)continue;
                if(power==q&&d<=400000)small.push_back({d,j});
                value+=(Q/power)*(q-1);
            }
            bool local=d%mod==0;
            common[j]=local?0:value;mixed[j]=local?value:0;
        }
        sort(small.begin(),small.end());
        for(int j=0;j<K&&j<(int)small.size();j++)masks[small[j].second].set(j);
        for(int t=i-1;t>=0;t--){
            fill(prev.begin(),prev.begin()+left[t],-1);
            for(int j=left[t];j<left[t+1];j++){
                int p=prev[j]=V[j].previous;
                masks[j]|=masks[p];common[j]+=common[p];mixed[j]+=mixed[p];
            }
            for(int u=t+1;u<i;u++){
                auto &st=starts[u];
                for(int k=0;k+1<(int)st.size();k++){
                    for(int j=st[k];j<st[k+1];j++)idx[V[j].parent]=j;
                    for(int j=st[k];j<st[k+1];j++){
                        int p=prev[V[j].parent];
                        if(p<0){prev[j]=-1;continue;}
                        int d=prev[j]=idx[p];
                        masks[j]|=masks[d];common[j]+=common[d];mixed[j]+=mixed[d];
                    }
                }
            }
        }
        Mask base;
        for(int j=0;j<K&&j<(int)small.size();j++)if(small[j].first%mod)base.set(j);
        for(int j=0;j<n;j++){
            auto &v=V[j];
            u64 mass=fl((u128)v.mass*1000,q*g);
            fee.add(masks[j],base,v.cell,common[j],mixed[j],delta,div,mass);
        }
        int pin=-1;
        if(q==13){
            for(int j=0;j<K&&j<int(small.size());j++)if(small[j].first==12)pin=j;
            assert(pin>=0 && !base.test(pin));
        }
        u128 gain=fee.solve(K,q,base,reps,pin);
        assert(gain<u128(scale)*scale);
        cout<<q<<" "<<number(gain)<<endl;
    }
    if(i==top)break;
#ifdef SHIFTQ_LAW
    ShiftQ law(i);
    u64 factor=q;while(factor<1000000)factor*=q;
    factor*=q-1;
    assert(!getenv("STARTQ"));
#endif
    vector<int> links(n);for(int j=0;j<n;j++)links[j]=j;
    for(u64 power=1;power<=cap/q;){
        power*=q;
        int head=V.size();starts[i].push_back(head);
        for(int j=0;j<n;j++){
            Point p=V[j];if(p.v>cap/power)continue;
            u64 mass=0;
#ifdef SHIFTQ_LAW
            if(i>=5)mass=law.positive(p.mass,power,common[j]+mixed[j],factor);
#else
            if(i>=5)mass=fl((u128)p.mass*1000*(q-1),(1000-th[i])*power*q);
#endif
            V.push_back({p.v*power,mass,j,links[j],p.cell});
            links[j]=int(V.size())-1;
        }
        if(head==(int)V.size())break;
    }
    starts[i].push_back(V.size());
    if(i>=5)for(int j=0;j<n;j++){
        int qg=(1000-th[i])*q;
#ifdef SHIFTQ_LAW
        V[j].mass=law.zero(V[j].mass,V[j].v,common[j]+mixed[j],factor,true);
#else
        V[j].mass=fl((u128)V[j].mass*(qg-1000),qg);
#endif
    }
 }

 return 0;
}
