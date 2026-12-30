// A tighter upper bound for the discount gap from the active *screened* pool.
#define main original_blocks_main
#include "../blocks273.cpp"
#undef main
constexpr int NP=5;
struct Total{
    vector<U> Z;
    U linear=0,threshold=0,all=0;
};
Total hist[NP];
struct FastPhase{
    int q; Gen g;
    unordered_map<U,array<U,NP>> weights;
    FastPhase(int q):q(q),g(q){}
    void assign(const Block&b,int k,U n,int idx,U mass){
        if(!k){
            auto &v=weights[n][idx];v=checked(v,mass);
            hist[idx].all=checked(hist[idx].all,mass);
            return;
        }
        k--;
        int p=g.R[b.fac[k]].p;
        for(int t=0;t<=b.power[k];t++){
            assign(b,k,n,idx,mass);
            if(t<b.power[k])n/=p;
        }
    }
    void row(Block b){
        U n=q*b.d;
        int idx=phase(n);assert(idx<NP);
        auto &s=hist[idx];
        Poly table[10];g.split(b,M/n,table);
        U suf=1,H=U(delta1000)*(q-1),divisors=1;
        for(int j=0;j<b.nfac;j++)divisors*=b.power[j]+1;
        for(int k=b.nfac;k>=0;k--){
            U v=0;
            for(int j=0;j<=J;j++){
                U a=table[k].a[j];if(!a)continue;
                W z=W(b.prob)*a;
                U w=U(z>>64)+bool(U(z));
                s.linear=checked(s.linear,w*(divisors/suf));
                if(j==J)continue;
                U T=flq(W(w)*H,(1000*suf)<<j);
                v=checked(v,min(w,T));
                s.threshold=checked(s.threshold,T);
            }
            if(v)assign(b,k,n,idx,v);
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
        Block b{};b.d=1;b.prob=g.zero;row(b);
        U masks[MAX/64];
        for(const auto &item:weights){
            U n=item.first;
            auto &v=item.second;
            int p=0;while(p<NP&&!v[p])p++;
            if(p==NP)continue;
            assert(phase(n)<=p);
            int len=phases[p].len,nb=(len+63)/64;
            fill(masks,masks+nb,~0ULL);if(len%64)masks[nb-1]>>=64-len%64;
            for(const auto &sc:screens){
                if(sc.p>=2*n+1)break;
                const U *src=bits.data()+sc.offset+sc.rem(n)*BLOCKS;
                for(int j=0;j<nb;j++)masks[j]&=src[j];
            }
            for(int a=p;a<NP;a++)if(v[a]){
                auto d=hist[a].Z.data();int size=phases[a].len;
                for(int j=0;j<(size+63)/64;j++){
                    U m=masks[j];
                    if(j*64+64>size)m&=(U(1)<<(size%64))-1;
                    for(;m;m&=m-1){
                        int k=j*64+__builtin_ctzll(m);
                        d[k]+=v[a]; // no larger than hist[a].all
                    }
                }
            }
        }
    }
};
int main(){
    M=300000000;delta1000=320;fast=0;init();
    for(int i=0;i<NP;i++)hist[i].Z.resize(phases[i].len);
    int k=0;
    for(int q:primes)if(q>=103&&q<5003){
        FastPhase(q).run();
        if(++k%20==0)cerr<<q<<" "<<(double)clock()/CLOCKS_PER_SEC<<endl;
    }
    cout<<ONE<<" "<<M<<" "<<delta1000<<" "<<NP<<"\n";
    for(int i=0;i<NP;i++){
        auto &s=hist[i];
        cout<<phases[i].umax<<" "<<s.linear<<" "<<s.threshold<<" "<<s.all;
        for(U v:s.Z)cout<<" "<<v;
        cout<<"\n";
    }
    cerr<<"cpu "<<(double)clock()/CLOCKS_PER_SEC<<endl;
}
