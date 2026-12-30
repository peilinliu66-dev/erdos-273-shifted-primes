#define main old_early_bound_273
#include "additive/early_bound.cpp"
#undef main
#include <string>
using I=__int128_t;
constexpr u64 scale=1000000000000000ull;
#include <array>
struct Point {u64 v,mass;int parent,previous,cell;};
static constexpr int step[]={1,2,4,8,16,32,48,64};
static u128 due[160][8][21][64];
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 assert(argc==3);
 u64 cap=stoull(argv[1]);
 int K=stoi(argv[2]);
 assert(cap>=10000 && cap<=10000000000ull && 1<=K && K<=64);
 vector<Point> V={{2,0,-1,-1,0}};
 vector<int> left(26);
 vector<vector<int>> starts(26);
 vector<u64> masks;vector<int> count,prev,idx;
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
        u128 prob[160]={};
        for(int j=0;j<n;j++){
            auto &v=V[j];const int r=v.cell;
            u64 mass=fl((u128)v.mass*1000,q*g);prob[r]+=mass;
            assert(0<=count[j] && count[j]<=20000);
            if(!masks[j]||!mass||1000*count[j]<=delta)continue;
            int Y=1000*count[j]-delta,z=__builtin_popcountll(masks[j]);
            u64 m=masks[j];int t=0,x[8]={};
            while(m){
                int l=__builtin_ctzll(m);m&=m-1;t++;
                for(int h=0;h<8;h++){
                    int r=step[h];
                    int v0=min({r*Y,64000*t,1000*r*t+(64-r)*delta});
                    assert(x[h]<=v0 && v0-x[h]<=64000);
                    due[v.cell][h][i-5][l]+=u128(mass)*(v0-x[h]);
                    x[h]=v0;
                }
            }
        }
        for(auto w:prob)assert(w<=scale*1000ull/(q*g));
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
 cout<<K<<" "<<cap<<"\n";
 for(int i=0;i<160;i++)for(int h=0;h<8;h++){
    for(int l=0;l<K;l++)for(int q=0;q<21;q++){
        u128 r=due[i][h][q][l];
        assert(r<=u128(scale)*64000);
        cout<<u64((r<<24)/(u128(scale)*64000))<<" ";
    }
    cout<<"\n";
 }
}
