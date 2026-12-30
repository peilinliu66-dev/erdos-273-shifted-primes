// A lower bound on the credits still available after Bank273::add.
// Work with truncated lists of local labels only. The DFS never changes a
// price: it allocates a nonnegative fraction of the residual to these labels.
#define FLAT_BANK
#include "ledger273.cpp"
#undef main
vector<pair<int,int>> DAG;
inline int join(int a,int b){
    if(!a||!b)return a|b;
    assert(DAG.size()<INT32_MAX-1);DAG.push_back({a,b});return DAG.size();
}
struct Pool{
    u64 B=0,C=0; int node=0,used=0;
    void merge(const Pool& b){B+=b.B;C+=b.C;used+=b.used;node=join(b.node,node);}
};
struct Tag{
    u64 d,w;bool old;
    u64 P[160]={};
    Tag(u64 d,u64 w,bool b):d(d),w(w),old(b){}
};
int main(int argc,char**argv){
    u64 cap=stoull(argv[1]);assert(cap>=1300000000 && cap<=100000000000ull);
    u64 bound=stoull(argv[3]);assert(400000<=bound&&bound<=cap);
    int top=25;vector<int> prev,idx;
    vector<Pool> A;
     vector<Point> V={{2,0,-1,-1,0}};
 vector<int> left(26);
 vector<vector<int>> starts(26);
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
        u64 Q=q;
        while(Q<1000000)Q*=q;
        u64 div=(Q/q)*(q-1),D=1000*div,fee=u64(th[i])*q*div;
        int g=1000-th[i];
        prev.resize(n);idx.resize(n);A.assign(n,Pool{});
        vector<pair<u64,int>> small;
        vector<Tag> T;T.reserve(80000);
        DAG.clear();
        for(int j=0;j<n;j++){
            u64 d=V[j].v,w=0;bool loc=d%6==0;
            if(d>100000000 && d>bound) continue;
            for(u64 p=q;p<=Q && (p==q||d<=bound);p*=q)if(good(p*d+1)){
                if(p==q && d<=400000)small.push_back({d,j});
                w+=(Q/p)*(q-1);
            }
            if(loc)A[j].C=w;else A[j].B=w;
        }
        sort(small.begin(),small.end());
        for(int k=0;k<512 && k<int(small.size());k++){
            auto [d,j]=small[k];
            if(d%6==0){assert(A[j].C>=div);A[j].used=1;}
        }
        for(int j=0;j<n;j++)if(A[j].C && V[j].v<=bound){
            auto &a=A[j];u64 d=V[j].v;
            if(a.used && cap>1300000000){T.emplace_back(d,D,true);a.node=-int(T.size());}
            u64 e=a.C-div*a.used;
            if(e){T.emplace_back(d,1000*e,false);a.node=join(a.node,-int(T.size()));}
        }
                for(int t=i-1;t>=0;t--){
            fill(prev.begin(),prev.begin()+left[t],-1);
            for(int j=left[t];j<left[t+1];j++){
                int p=prev[j]=V[j].previous;
                A[j].merge(A[p]);
            }
            for(int u=t+1;u<i;u++){
                auto &st=starts[u];
                for(int k=0;k+1<(int)st.size();k++){
                    for(int j=st[k];j<st[k+1];j++)idx[V[j].parent]=j;
                    for(int j=st[k];j<st[k+1];j++){
                        int p=prev[V[j].parent];
                        if(p<0){prev[j]=-1;continue;}
                        int d=prev[j]=idx[p];
                        A[j].merge(A[d]);
                    }
                }
            }
        }

        int stack[128];
        for(int j=0;j<n;j++){
            auto v=V[j];auto a=A[j];
            u64 mass=fl(u128(v.mass)*1000,q*g);
            if(!mass||!a.node)continue;
            bool done=v.v<=1300000000;
            u64 slack=max(fee,a.B*1000)-a.B*1000;
            if(done)slack+=D*a.used;
            u64 left=max(slack,a.C*1000)-slack;
            int sz=1;stack[0]=a.node;
            while(left && sz){
                int k=stack[--sz];
                if(k>0){
                    auto [x,y]=DAG[k-1];assert(sz<=126);
                    stack[sz++]=y;stack[sz++]=x;
                }else{
                    assert(k<0);auto &t=T[-k-1];
                    if(done&&t.old)continue;
                    u64 take=min(left,t.w);left-=take;
                    u64 z=fl(u128(mass)*take*1000,D);
                    assert(t.P[v.cell]<=UINT64_MAX-z);
                    t.P[v.cell]+=z;
                }
            }
        }
        ofstream f(string(argv[2])+to_string(q)+".aux",ios::binary);
        int nnz=0,z=0;
        for(auto&t:T){
            if(!*max_element(t.P,t.P+160))continue;
            u64 code=2*t.d+t.old;
            f.write((char*)&code,8);f.write((char*)t.P,sizeof t.P);
            nnz++;for(u64 v:t.P)z+=v>0;
        }
        f.close();assert(f);
        cerr<<q<<" "<<n<<" "<<DAG.size()<<" labels "<<nnz<<" active "<<z<<endl;
    }
        if(i==top)break;
#ifdef SHIFTQ_LAW
    ShiftQ law(i);
    u64 factor=q;while(factor<1000000)factor*=q;
    factor*=q-1;
#endif
    vector<int> links(n);for(int j=0;j<n;j++)links[j]=j;
    for(u64 power=1;power<=cap/q;){
        power*=q;
        int head=V.size();starts[i].push_back(head);
        for(int j=0;j<n;j++){
            Point p=V[j];if(p.v>cap/power)continue;
            u64 mass=0;
#ifdef SHIFTQ_LAW
            if(i>=5)mass=law.positive(p.mass,power,A[j].B+A[j].C,factor);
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
        V[j].mass=fl((u128)V[j].mass*(qg-1000),qg);
    }
 }

 return 0;
}



