// Exact total charge of each representative block, by phase and residue.
#define main old_blocks273_main
#include "../blocks273.cpp"
#undef main
struct Stats{
    U amount[1155]={},linear=0;
    W threshold=0;
    void put(int r,U v,U amountJ){
        amount[r]=checked(amount[r],v);linear=checked(linear,checked(v,amountJ));
    }
};
Stats tab[16];
U countRows=0;
struct PhaseTotals{
    int q;Gen g;
    PhaseTotals(int q):q(q),g(q){}
    void charge(const Block&b,int k,U n,Stats &s,U w,U j)const{
        if(!k){s.put(n%1155,w,j);return;}
        k--;
        int p=g.R[b.fac[k]].p;
        for(int t=0;t<=b.power[k];t++){
            charge(b,k,n,s,w,j);
            if(t<b.power[k])n/=p;
        }
    }
    void row(Block b){
        countRows++;
        U n=q*b.d;
        auto &s=tab[phase(n)];
        Poly table[10];g.split(b,M/n,table);
        U suf=1,H=U(delta1000)*(q-1);
        for(int k=b.nfac;k>=0;k--){
            U v=0,old=0;
            for(int j=0;j<=J;j++){
                U a=table[k].a[j];if(!a)continue;
                W z=W(b.prob)*a;
                U w=U(z>>64)+bool(U(z));
                if(j==J){old=w;continue;}
                v=checked(v,w);
                s.threshold+=flq(W(w)*H,(1000*suf)<<j);
            }
            if(old||v)charge(b,k,n,s,v,old);
            if(k)suf*=b.power[k-1]+1;
        }
        int last=b.nfac?b.fac[b.nfac-1]:-1;
        for(int j=max(0,last);j<g.n;j++){
            auto [p,a,d]=g.R[j];
            if(n*p>M)break;
            Block r=b;r.d*=p;
            if(j==last){
                r.power[r.nfac-1]++;r.prob=upq(r.prob,p);
            }else{
                assert(r.nfac<9);r.fac[r.nfac]=j;r.power[r.nfac++]=1;
                r.prob=upq(W(r.prob)*a,d*p);
            }
            row(r);
        }
    }
    void run(){
        Block b{};b.d=1;b.prob=g.zero;
        row(b);
    }
};
int main(){
    M=300000000;delta1000=320;fast=0;init();
    int k=0;
    for(int q:primes)if(q>=103&&q<5003){
        PhaseTotals(q).run();
        if(++k%50==0)cerr<<q<<" "<<countRows<<" "<<(double)clock()/CLOCKS_PER_SEC<<endl;
    }
    cout<<ONE<<" "<<M<<" "<<delta1000<<" "<<countRows<<"\n";
    U all=0;
    for(int i=0;i<(int)phases.size();i++)if(tab[i].linear){
        auto &s=tab[i];all=checked(all,s.linear);
        assert(s.threshold<=UINT64_MAX);
        cerr<<setprecision(13)<<phases[i].umax<<" "<<(long double)s.linear/ONE<<" "<<(long double)s.threshold/ONE<<endl;
        cout<<phases[i].umax<<" "<<s.linear<<" "<<(U)s.threshold;
        for(auto w:s.amount)cout<<" "<<w;
        cout<<"\n";
    }
    cerr<<"all "<<(long double)all/ONE<<" "<<countRows<<" cpu "<<(double)clock()/CLOCKS_PER_SEC<<endl;
}
