// For a mixed group with p exactly to the first power:
// if a base address has only one available first digit of p, its label
// is either impossible there or puts no further constraint on that axis.
int drops(const Group&g){return (g.addr-1)/55440;}
int actualmask(const Group&g,int i){
    int single=(depcount[i]==1?4:0)|(rowcount[i]==1?8:0)|(colcount[i]==1?16:0);
    return g.mask&~(single&drops(g));
}
void applygroup(int d,int a,vector<Remap>&save,bool undo=false){
    auto &g=groups[d];int p=__builtin_ctz(g.mask);
    if(!undo){
        save.clear();save.reserve(g.fiber[a].size());
        for(int i:g.fiber[a]){
            u64 old=surv[p][i];if(!old)continue;
            u64 fee=g.lo/g.den[i],now=old>fee?old-fee:0;
            save.push_back({i,old,now,{}});
            auto&r=save.back();surv[p][i]=now;
            for(int u=0;u<32;u++)if(!(u&g.mask)){
                u64 x=cur[u][i];r.old[u]=x;
                cur[u][i]=((u128)x*now+old-1)/old;
            }
        }
    }
    for(int j:g.affected){
        auto&t=groups[j];
        for(auto&r:save){
            int i=r.index,z=actualmask(t,i),v=t.den[i];
            if(z&g.mask)continue;
            u64 delta=(r.old[z]+v-1)/v-(cur[z][i]+v-1)/v;
            if(undo)t.cost[t.bin[i]]+=delta;else t.cost[t.bin[i]]-=delta;
        }
    }
    if(undo)for(auto&r:save){
        surv[p][r.index]=r.ratio_old;
        for(int u=0;u<32;u++)if(!(u&g.mask))cur[u][r.index]=r.old[u];
    }
}
