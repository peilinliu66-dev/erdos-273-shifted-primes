// Six-address ledger evaluation for 16 independent objective vectors.
// Floating operations only suggest feasible fractional allocations. Each
// column is rounded and billed independently by Row273::accounting.
#define BANK_AS_LIB
#include "flatbank273.cpp"
#undef main
#include <immintrin.h>
namespace band273 {
using V=__m512;
constexpr int lanecount=16;
struct alignas(64) Block { V a; operator V() const{return a;} Block& operator=(V v){a=v;return *this;} };
inline V f(float x){return _mm512_set1_ps(x);}
inline V vmax(V a,V b){return _mm512_max_ps(a,b);}
inline V vmin(V a,V b){return _mm512_min_ps(a,b);}
inline V clip(V x){return vmax(f(0),vmin(f(1),x));}
inline V choose(__mmask16 m,V a,V b){return _mm512_mask_blend_ps(m,b,a);}
inline __mmask16 gt(V a,V b){return _mm512_cmp_ps_mask(a,b,_CMP_GT_OQ);}
struct Lane {
    Row273 r;
    u128 paid=0,bound=0;
};
struct Pack {
    vector<Block> y,price,x,z,direct,pot,grad,scl,u;
    array<Lane,lanecount> lanes;
    int count;
    void run(Slice& s,Bill273* bills,int d,int reps,u128*out){
        count=d;
        const u64 unit=Bill273::unit,T=unit*Bank273::grid;
        for(int h=0;h<count;h++){
            auto& B=bills[h];auto& l=lanes[h];auto& r=l.r;
            r.init(s.K,6,s.base);
            r.pin=s.pick;
            for(int c=0;c<160;c++)l.paid+=(s.cut[0][c]*B.P[c]+s.cut[1][c]*B.M[c])/Bank273::grid;
            for(int i=0;i<s.K;i++){
                u128 v[6]={};
                for(int c=0;c<160;c++)if(s.fixed[i][c]){
                    u64 a=s.fixed[i][c];
                    for(int j=0;j<6;j++)v[j%r.len[i]]+=u128(a)*B.W[c][j];
                }
                for(int j=0;j<r.len[i];j++){
                    u128 val=(v[j]+T-1)/T;
                    r.rigid[r.start[i]+j]=val*Row273::D;
                    r.direct[r.start[i]+j]=double(val)*1.e-19;
                }
            }
            for(const auto& t:s.items){
                u128 col[6]={};
                for(auto& v:t.rows)for(int j=0;j<6;j++)col[j]+=u128(v.mass)*B.W[v.cell][j];
                for(int j=0;j<6;j++){
                    assert(col[j]/T<UINT64_MAX);
                    r.add(t.m,j,t.n,ce(col[j],T));
                }
            }
        }
        const auto& a=lanes[0].r;
        for(int h=1;h<count;h++){
            const auto& b=lanes[h].r;
            assert(a.col==b.col&&a.pos==b.pos&&a.end==b.end&&a.quota==b.quota);
        }
        auto mat=[&](auto ptr,vector<Block>& v){
            int n=(a.*ptr).size();v.resize(n);
            for(int i=0;i<n;i++){
                alignas(64) float A[lanecount]={};
                for(int j=0;j<count;j++)A[j]=(lanes[j].r.*ptr)[i];
                v[i]=_mm512_load_ps(A);
            }
        };
        mat(&Row273::mass,price);mat(&Row273::direct,direct);mat(&Row273::pot,pot);
        x.resize(a.dim);z.resize(a.dim);grad.resize(a.dim);scl.resize(a.dim);u.resize(a.dim);
        y.resize(a.plan.size());
        for(int k=0;k<s.K;k++){
            int lo=a.start[k],hi=lo+a.len[k];
            V mx=f(1.e-31f);
            for(int j=lo;j<hi;j++)mx=vmax(mx,vmax(pot[j],f(.3f)*direct[j].a));
            for(int j=lo;j<hi;j++)scl[j]=f(.38f)/mx;
        }
        for(int pin=0;pin<(s.pick<0?1:a.len[s.pick]);pin++){
            solve(a,pin,reps);
            for(int h=0;h<count;h++){
                auto& l=lanes[h];auto& r=l.r;
                r.chosen=pin;
                for(size_t i=0;i<y.size();i++)r.plan[i]=y[i].a[h];
                l.bound=max(l.bound,r.accounting(r.plan));
            }
        }
        for(int h=0;h<count;h++){
            const auto& l=lanes[h];
            out[h]+=l.paid<=l.bound*unit?0:l.paid-l.bound*unit;
        }
    }
    void solve(const Row273&r,int pin,int reps){
        for(int k=0;k<int(r.start.size());k++){
            int lo=r.start[k],hi=lo+r.len[k];
            for(int j=lo;j<hi;j++)x[j]=f(1.f/r.len[k]);
        }
        grad=direct;
        // Reuse neither the plan from an earlier pin nor coefficients from another lane.
        for(int i=0;i<r.n;i++){
            V g=f(float(r.quota[i])/(r.end[i]-r.pos[i]));
            V h=g*price[i].a;
            for(int j=r.pos[i];j<r.end[i];j++){
                y[j]=g;int t=r.col[j];grad[t]=grad[t].a+h;
            }
        }
        for(int it=0;it<reps;it++){
            for(int k=0;k<int(r.start.size());k++){
                int a=r.start[k],b=a+r.len[k];
                if(k==r.pin){
                    for(int j=a;j<b;j++)z[j]=f(j==a+pin?1.f/.38f:0.f);
                    continue;
                }
                V q=grad[a];
                for(int j=a+1;j<b;j++)q=vmax(q,grad[j]);
                V v=f(-1.f);
                for(int j=a;j<b;j++){
                    V val=x[j].a+(grad[j].a-q)*scl[j].a;
                    v+=val;u[j]=val;
                }
                v*=f(1.f/(b-a));
                for(int h=1;h<b-a;h++){
                    V w=f(-1.f),cnt=f(0.f);
                    for(int j=a;j<b;j++){
                        auto active=gt(u[j],v);
                        w=_mm512_mask_add_ps(w,active,w,u[j]);cnt=_mm512_mask_add_ps(cnt,active,cnt,f(1));
                    }
                    v=w/vmax(cnt,f(1));
                }
                for(int j=a;j<b;j++){
                    V va=vmax(f(0.f),u[j].a-v);
                    z[j]=(va+va-x[j].a)*f(1.f/.38f);
                    x[j]=va;
                }
            }
            grad=direct;
            alignas(64) V raw[64*WIDTH];
            for(int i=0;i<r.n;i++){
                const int a=r.pos[i],b=r.end[i],len=b-a;
                V need=f(float(r.quota[i])),v=f(0);
                for(int j=a;j<b;j++)v+=(raw[j-a]=y[j].a-z[r.col[j]].a);
                V m=(v-need)*f(1.f/len),lo=f(-7),hi=f(7);
                __mmask16 changing=0xffff;
                for(int l=0;l<7;l++){
                    V e=f(0),cnt=f(0);
                    for(int j=0;j<len;j++){
                        V a0=raw[j]-m,t=clip(a0);
                        e+=t;
                        cnt=_mm512_mask_add_ps(cnt,_mm512_cmp_ps_mask(a0,t,_CMP_EQ_OQ),cnt,f(1));
                    }
                    e-=need;
                    changing &= gt(_mm512_abs_ps(e),f(.00002f));
                    if(!changing)break;
                    lo=choose(gt(e,f(0)),m,lo);hi=choose(gt(e,f(0)),hi,m);
                    V next=m+e/vmax(cnt,f(1));
                    auto ok=gt(next,lo)&gt(hi,next)&gt(cnt,f(0));
                    m=choose(changing,choose(ok,next,(lo+hi)*f(.5f)),m);
                }
                V mass=price[i];
                for(int j=a;j<b;j++){
                    V p=clip(raw[j-a]-m);y[j]=p;
                    int k=r.col[j];grad[k]=grad[k].a+mass*p;
                }
            }
        }
    }
};
}
#ifdef EXTRA_BAND
#include "extra273.hpp"
#endif
#ifndef BAND_AS_LIB
int main(int argc,char**argv){
    using namespace band273;
    assert(argc>=5&&string(argv[1])=="run");
    int reps=stoi(argv[3]);assert(reps>=0);
    vector<Slice> s(26);
#ifdef EXTRA_BAND
    vector<extra273::Simple> aug(26);
#endif
    for(int i=5;i<26;i++){
        s[i].read(argv[2]+to_string(pp[i])+".tiny",true);
        assert(s[i].q==pp[i]);
#ifdef EXTRA_BAND
        string fn=argv[2];assert(s[i].K==512);
        aug[i].load(s[i],fn.substr(0,fn.find_last_of('/')+1));
#endif
    }
    for(int j=4;j<argc;j+=lanecount){
        int n=min(lanecount,argc-j);Bill273 fees[lanecount];u128 ans[lanecount]={};
        for(int k=0;k<n;k++)fees[k].read(argv[j+k]);
        for(int i=5;i<26;i++){
            auto c=clock();
#ifdef EXTRA_BAND
            for(int k=0;k<n;k++)ans[k]+=aug[i].savings(fees[k]);
#endif
            Pack p;p.run(s[i],fees,n,(i==5?2*reps:i<=10?reps:reps/2),ans);
            if(getenv("TIMED"))cerr<<s[i].q<<" "<<double(clock()-c)/CLOCKS_PER_SEC<<"\n";
        }
        for(int k=0;k<n;k++)cout<<argv[j+k]<<" "<<number(ans[k])<<endl;
    }
}
#endif
