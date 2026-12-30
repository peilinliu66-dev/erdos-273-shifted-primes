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
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 u64 cap;
 int K,np,rows;
 cin>>cap>>K>>np>>rows;
 assert(cin && cap>=2 && cap<=10000000000ull && 1<=K && K<=64 && np>=0 && np<=2048 && rows>=0);
 vector<vector<array<int,64>>> order(np,vector<array<int,64>>(21));
 for(auto& a:order)for(auto& b:a){
    u64 seen=0;
    for(int j=0;j<K;j++){
        int d;cin>>d;assert(cin && d>=0 && d<K && !(seen>>d&1));seen|=1ull<<d;b[j]=d;
    }
 }
 vector<vector<Take>> planes(160);
 u64 sum=0;
 for(int i=0;i<rows;i++){
    int o,c,a,b;u64 p;cin>>o>>c>>a>>b>>p;
    assert(cin && o>=0&&o<np&&c>=0&&c<160&&a>=0&&b>=0&&max(a,b)==100&&p<=scale-sum);
    sum+=p;planes[c].push_back({o,a,b,p});
 }
 vector<Point> V={{2,0,-1,-1,0}};
 vector<int> left(26);
 vector<vector<int>> starts(26);
 vector<u64> masks;vector<int> count,prev,idx;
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
    if(i>=5){
        int g=1000-th[i],delta=th[i]*q;
        vector<pair<u64,int>> small;
        masks.assign(n,0);count.resize(n);prev.resize(n);idx.resize(n);
        for(int j=0;j<n;j++){
            const u64 d=V[j].v;count[j]=good(q*d+1);
            if(count[j]&&d<=10000)small.push_back({d,j});
        }
        sort(small.begin(),small.end());
        for(int j=0;j<K&&j<(int)small.size();j++)masks[small[j].second]=1ull<<j;
        for(int t=i-1;t>=0;t--){
            fill(prev.begin(),prev.begin()+left[t],-1);
            for(int j=left[t];j<left[t+1];j++){
                int p=prev[j]=V[j].previous;
                masks[j]|=masks[p];count[j]+=count[p];
            }
            for(int u=t+1;u<i;u++){
                auto &st=starts[u];
                for(int k=0;k+1<(int)st.size();k++){
                    for(int j=st[k];j<st[k+1];j++)idx[V[j].parent]=j;
                    for(int j=st[k];j<st[k+1];j++){
                        int p=prev[V[j].parent];
                        if(p<0){prev[j]=-1;continue;}
                        int d=prev[j]=idx[p];
                        masks[j]|=masks[d];count[j]+=count[d];
                    }
                }
            }
        }
        I u[64]={},constant=0;
        u128 prob[160]={};
        for(int j=0;j<n;j++){
            auto &v=V[j];const int r=v.cell;
            u64 mass=fl((u128)v.mass*1000,q*g);prob[r]+=mass;
            assert(0<=count[j] && count[j]<=20000);
            if(!masks[j]||!mass||1000*count[j]<=delta)continue;
            int Y=1000*count[j]-delta,z=__builtin_popcountll(masks[j]);
            for(const auto &a:planes[r]){
                const auto &pi=order[a.order][i-5];
                I w=I(a.pay)*mass;
                int x=phi(a.a,a.b,delta,Y,z,0);
                constant+=w*x;
                int used=0;u64 m=masks[j];
                for(int b=0;m;b++){
                    int l=pi[b];
                    if(!((m>>l)&1))continue;
                    m^=1ull<<l;
                    int y=phi(a.a,a.b,delta,Y,z,++used);
                    u[l]+=w*(y-x);x=y;
                }
            }
        }
        for(auto w:prob)assert(w<=scale*1000ull/(q*g));
        anchor+=constant;
        for(int j=0;j<K;j++)if(u[j]<0)negative-=u[j];
        debit=anchor-negative;
    }
    if(i==25)break;
    vector<int> links(n);for(int j=0;j<n;j++)links[j]=j;
    for(u64 power=1;power<=cap/q;){
        power*=q;
        int head=V.size();starts[i].push_back(head);
        for(int j=0;j<n;j++){
            Point p=V[j];if(p.v>cap/power)continue;
            u64 mass=0;
            if(i>=5)mass=fl((u128)p.mass*1000*(q-1),(1000-th[i])*power*q);
            V.push_back({p.v*power,mass,j,links[j],p.cell});
            links[j]=int(V.size())-1;
        }
        if(head==(int)V.size())break;
    }
    starts[i].push_back(V.size());
    if(i>=5)for(int j=0;j<n;j++){
        int qg=(1000-th[i])*q;
        V[j].mass=fl((u128)V[j].mass*(qg-1000),qg);
    }
 }
 cout<<number(debit)<<" "<<number(anchor)<<" "<<number(negative)<<"\n";
 return 0;
}

