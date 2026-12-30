// Exact prime counts on the floor-quotient lattice of 2^k.
// Standard C++17. No input files.
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
using u64=uint64_t;
int main(int argc, char** argv) {
    int k=argc>1?std::atoi(argv[1]):38;
    if(k<28||k>42)return 1;
    const u64 n=u64(1)<<k;
    u64 m=std::sqrt(double(n));
    if(m*m>n||(m+1)*(m+1)<=n)return 2;
    std::vector<u64> small(m+1),big(m+1);
    for(u64 i=1;i<=m;i++) { small[i]=i-1;big[i]=n/i-1; }
    for(u64 p=2;p<=m;p++) {
        if(small[p]==small[p-1])continue;
        const u64 pm=small[p-1],pp=p*p,up=std::min(m,n/pp);
        for(u64 j=1;j<=up;j++){
            u64 v=j*p;
            big[j]-=(v<=m?big[v]:small[n/v])-pm;
        }
        for(u64 v=m;v>=pp;v--)small[v]-=small[v/p]-pm;
    }
    for(u64 i=1;i<=n/(u64(1)<<26);i++) std::cout<<n/i<<" "<<big[i]<<"\n";
}

