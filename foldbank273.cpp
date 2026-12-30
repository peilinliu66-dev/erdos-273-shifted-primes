// Reduce a charge constraint to its intersection with a common set of labels.
// Remaining selected items are paid in full. Rows with identical reduced data
// are allowed to use the very same allocation at a given residue.
#define BAND_AS_LIB
#define EXTRA_BAND
#include "band273.cpp"
using namespace std;
struct Tiny {
    Mask m;
    int n;
    bool operator==(const Tiny&b)const{return n==b.n&&m==b.m;}
};
struct KeyTiny {size_t operator()(const Tiny&v)const{return Key()(v.m)+v.n*2791;}};
struct Fold {
    Slice s;
    vector<Ticket> flex;
    unordered_map<Tiny,int,KeyTiny> tab;
    size_t dim=0;
    void keep(int i,const Ticket&t){
        assert(i<s.K);
        for(auto v:t.rows){
            u64& a=s.fixed[i][v.cell];
            assert(UINT64_MAX-a>=v.mass);a+=v.mass;
        }
    }
    void put(const Mask&m,int n,const Ticket&t){
        if(n==0)return;
        assert(n<=m.count());
        if(n==m.count()){
            for(int b=0;b<WIDTH;b++)for(u64 l=m.v[b];l;l&=l-1)keep(64*b+__builtin_ctzll(l),t);
            return;
        }
        auto it=tab.emplace(Tiny{m,n},int(flex.size()));
        if(it.second){dim+=m.count();flex.push_back({m,{},n,0});}
        auto &buf=flex[it.first->second].rows;
        for(auto v:t.rows){
            bool found=false;
            for(auto&u:buf)if(v.cell==u.cell){found=true;assert(UINT64_MAX-u.mass>=v.mass);u.mass+=v.mass;break;}
            if(!found)buf.push_back(v);
        }
    }
    // Put paired members of the keep and drop sets into shared capacity-one rows.
    // Select exactly one from each such pair; leave the other decisions fixed.
    void exchange(const Ticket&t,int h,int how){
        Mask in={};t.take(s.base,[&](int i){in.set(i);});
        Mask avail=t.m&~in;
        int u[512],v[512],a=0,b=0;
        auto next=[&](const Mask& m,int i,int*k,int&n){
            for(int j=0;j<WIDTH;j++){
                u64 p=m.v[j]&(i?s.base.v[j]:~s.base.v[j]);
                for(;p;p&=p-1){
                    int g=j*64+__builtin_ctzll(p);
                    if(g<h)k[n++]=g;else if(in.test(g))keep(g,t);
                }
            }
        };
        for(int j:{0,1}){
            next(in,j^((how/2)&1),u,a);
            next(avail,j^((how/4)&1),v,b);
        }
        if(how&1)reverse(u,u+a);
        if(how&8)reverse(v,v+b);
        int d=min(a,b);
        for(int j=0;j<d;j++){
            Mask m={};m.set(u[j]);m.set(v[j]);put(m,1,t);
        }
        for(int j=d;j<a;j++)keep(u[j],t);
    }
    void shrink(int cap,int h,int scheme){
        sort(s.items.begin(),s.items.end(),[](const auto&x,const auto&y){return x.importance>y.importance;});
        size_t sofar=0;
        for(auto &t:s.items){
            if(sofar<size_t(cap)&&t.n<t.m.count()){put(t.m,t.n,t);sofar+=t.m.count();continue;}
            if(t.n==t.m.count()||h==0){
                t.take(s.base,[&](int i){keep(i,t);});continue;
            }
            if(scheme>=16){exchange(t,h,scheme-16);continue;}
            Mask m={};int z=t.m.count();
            for(int j=0;j<WIDTH;j++)m.v[j]=t.m.v[j]&(h>=64*j+64?~u64(0):h<=64*j?0:((u64(1)<<(h-64*j))-1));
            int sub=m.count();
            int quota=0;
            if(scheme==0){
                t.take(s.base,[&](int i){if(m.test(i))quota++;else keep(i,t);});
            }else{
                int original=(m&~s.base).count();
                int target=scheme==1?(sub+1)/2:scheme==2?original:scheme==3?(sub*t.n+z/2)/z:sub/3;
                int lo=max(0,t.n-z+sub),hi=min(sub,t.n);
                quota=min(hi,max(lo,target));
                if(sub>1)quota=min(sub-1,max(1,quota));
                assert(quota>=lo&&quota<=hi);
                if(t.n>quota){
                    Ticket rest{t.m&~m,{},t.n-quota,0};
                    rest.take(s.base,[&](int i){keep(i,t);});
                }
            }
            put(m,quota,t);
        }
        s.items.swap(flex);
    }
    void save(string file){
        ofstream f(file,ios::binary);assert(f);
        size_t k=s.items.size();
        wr(f,s.q);wr(f,s.K);wr(f,s.base);wr(f,s.pick);wr(f,s.cut);wr(f,k);
        for(auto& t:s.items)t.put(f);
        for(auto& r:s.fixed)wr(f,r);
        f.close();assert(f);
    }
};
int main(int argc,char** argv){
    assert(argc>=6);
    int cap=stoi(argv[3]),h=stoi(argv[4]),kind=stoi(argv[5]);
    assert(cap>=0&&0<=h&&h<=512&&kind>=0);
    for(int i=5;i<26;i++){
        int q=pp[i];if(argc>6&&q>stoi(argv[6]))break;
        Fold z;z.s.read(string(argv[1])+to_string(q)+".rack",false);
        assert(z.s.q==q);
        z.shrink(i==5?cap/2:cap,h,kind);
        z.save(string(argv[2])+to_string(q)+".tiny");
        cout<<q<<" "<<z.s.items.size()<<" "<<z.dim<<endl;
    }
}

