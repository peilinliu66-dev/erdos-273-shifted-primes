#define main old_early_bound_273
#include "additive/early_bound.cpp"
#undef main
#include <string>
using I=__int128_t;
constexpr u64 scale=1000000000000000ull;
#include <array>
struct Point {u64 v,mass;int parent,previous,cell;};
static u64 due[160][21][64];
constexpr int hubs=6;
static u64 flow[160][21][hubs][64];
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
            u64 m=masks[j];
            int h=min(z/2,__builtin_popcountll(m&((1ull<<hubs)-1)));
            if(h){
                int a[64],k=0;
                for(u64 b=m;b;b&=b-1)a[k++]=__builtin_ctzll(b);
                assert(k==z);
                u64 f=fl(u128(mass)*min({Y,delta,1000*h}),h*(z-h));
                for(int l=0;l<h;l++)for(int w=h;w<z;w++){
                    int x=a[l],y=a[w];assert(x<hubs&&x<y);
                    u64 &v0=flow[r][i-5][x][y];
                    assert(f<=1000ull*scale-v0);
                    v0+=f;
                }
            }
            while(m&&Y>0){
                int l=__builtin_ctzll(m);m&=m-1;
                u64 p=mass*min(Y,1000);
                auto& v0=due[r][i-5][l];
                assert(v0<=1000ull*scale && p<=1000ull*scale-v0);
                v0+=p;
                Y-=1000;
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
 cout<<K<<" "<<cap<<" "<<hubs<<"\n";
 auto out=[](u64 v){
    assert(v<=scale*1000);
    cout<<fl(u128(v)<<26,scale*1000)<<" ";
 };
 for(int c=0;c<160;c++){
    for(int q=0;q<21;q++)for(int i=0;i<K;i++)out(due[c][q][i]);
    cout<<"\n";
 }
 for(int q=0;q<21;q++)for(int c=0;c<160;c++){
    for(int h=0;h<hubs;h++)for(int l=0;l<K;l++)out(flow[c][q][h][l]);
    cout<<"\n";
 }
}
