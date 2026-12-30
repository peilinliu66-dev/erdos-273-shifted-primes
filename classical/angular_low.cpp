// First-moment lower bound for the proxy prices. Run angular_low_make.py first.
#include <immintrin.h>
#ifdef ANGULAR_MID
#define LATE_PULSE
#define PULSE_SIMD
#endif
#include "angular_smooth.hpp"
static bool prime(int p){
 if(p<2)return false;
 for(int i=2;i*i<=p;i++)if(p%i==0)return false;
 return true;
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    readroots();
#ifdef ANGULAR_MID
    constexpr int count=512,P=151;
    Data d("mid.dat");
#else
#ifndef LOWER_TRIAL_CAP
#define LOWER_TRIAL_CAP 127
#endif
    constexpr int count=2048,P=LOWER_TRIAL_CAP;
    static_assert(127<=P && P<=251);
    Data d("high32.dat");
#endif
    Smooth f(2,2000000,105);
    check(f.n>=count);
    int peak=*max_element(f.D.begin(),f.D.begin()+count);
    int nt=lower_bound(d.grid.begin(),d.grid.end(),peak)-d.grid.begin();
    check(nt>16);
    Hist gross(d,1155,0,0,nt);
    size_t step=size_t(count)*nt;
    vector<double> losses(480*step);
    double start=now();
    for(int p=13;p<=P;p+=2)if(prime(p)){
        Hist h(d,1155,p,0,nt);auto hp=f.hit(p);
        for(int r=0;r<480;r++){
            auto dest=losses.data()+r*step;
            for(int i=0;i<count;i++)if(f.wc[r][i]){
                auto mu=h.at(r+480*hp[i]);
                auto dst=dest+size_t(i)*nt;
                for(int k=0;k<nt;k++)dst[k]+=mu[k];
            }
        }
        cerr<<"through "<<p<<" elapsed "<<now()-start<<endl;
    }
    vector<double> low(count);
    for(int r=0;r<480;r++){
        auto w=gross.at(r);auto base=losses.data()+r*step;
        for(auto [i,j]:f.edges)if(i<count){
            auto a=base+size_t(i)*nt,b=base+size_t(j)*nt;
            for(int k=0;k<nt;k++)a[k]+=b[k];
        }
        for(int i=0;i<count;i++){
            auto a=base+size_t(i)*nt;
            int y=f.y[r][i];
            for(int k=0;k<nt&&d.grid[k]<y;k++){
                double v=(y-d.grid[k])*w[k]*(1.-1.e-10)-a[k]*(1.+1.e-10);
                low[i]+=max(0.,v);
            }
        }
    }
    ofstream out(argv[1]);
    check(bool(out));out<<P<<" "<<count<<" "<<nt<<" "<<peak<<"\n";
    out<<setprecision(17);
    for(int i=0;i<count;i++)out<<f.x[i]<<" "<<f.D[i]<<" "<<low[i]<<"\n";
    check(bool(out));
    cerr<<"cpu "<<(double)clock()/CLOCKS_PER_SEC<<endl;
}
