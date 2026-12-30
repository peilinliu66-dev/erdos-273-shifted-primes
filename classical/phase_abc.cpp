// Only the full linear majorant, by 1155 residue, for A B C.
#define main original_upper_main
#include "../upper273.cpp"
#undef main
constexpr U cutoffs[]={300000000U,2400000000U,24000000000ULL,100000000000ULL};
U tab[3][1155],total[3],number[3];
void visit(int lo,int end,U n,U w){
    if(n>cutoffs[0]){
        int a=int(n>cutoffs[1])+int(n>cutoffs[2]);
        total[a]=plusc(total[a],w);
        auto &z=tab[a][n%1155];z=plusc(z,w);
        number[a]++;
    }
    for(int i=lo;i<end;i++){
        const auto &p=md::primes[i];if(n*p.p>cutoffs[3])break;
        U u=n,v=up(W(w)*p.n,U(p.p)*p.d);
        for(int k=1;k<=md::E && u*p.p<=cutoffs[3];k++){
            u*=p.p;
            visit(i+1,end,u,v);
            if(u*p.p>cutoffs[3])break;
            v=up(v,p.p);
        }
    }
}
int main(){
    md::setup("mid.params");
    for(int i=0;i<int(md::primes.size());i++){
        const auto &p=md::primes[i];
        if(p.p>=103 && p.p<=5002)visit(0,i,p.p,up(W(F)*p.n,U(p.d)*p.p));
    }
    for(int t=0;t<3;t++){
        cout<<cutoffs[t]<<" "<<cutoffs[t+1]<<" "<<number[t]<<" "<<total[t];
        for(U v:tab[t])cout<<" "<<v;
        cout<<"\n";
    }
    cerr<<"cpu "<<(double)clock()/CLOCKS_PER_SEC<<endl;
}
