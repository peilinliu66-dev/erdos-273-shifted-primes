// Jointly maximize the exact first-trigger charge over addresses of all
// simple moduli whose non-base support is {5,j}, j=7 or 11.
namespace united {
struct Family{
    int sz,orig[12],dmask;
    u64 row[12][144],anchor[12][144],piles[12][144],dif[144],hi[12],tail[13];
    int count[12],order[12][144],visits;
    void init(int mask,int label){
        sz=0;dmask=mask;
        for(int j=k;j<m;j++){
            auto&g=groups[j];
            if(g.mask!=mask||drops(g)!=mask||g.hi!=S)continue;
            int nom=(g.addr-1)%55440+1;
            assert(nom==g.d*(mask==12?35:55)&&sz<12);
            orig[sz++]=j;
        }
        if(sz<2||n>64){sz=0;return;}
        sort(orig,orig+sz,[&](int i,int j){return groups[i].d<groups[j].d;});
        assert((groups[orig[0]].addr-1)%55440+1==label);
        for(int a=0;a<sz;a++){
            auto &g=groups[orig[a]];
            fill_n(piles[a],g.d,0);
            for(int i=0;i<n;i++){
                piles[a][g.bin[i]]|=1ULL<<i;
                if(a>=1)assert(cap::rates[orig[0]][i]<=cap::rates[orig[1]][i]&&cap::rates[orig[a]][i]==cap::rates[orig[1]][i]);
            }
            count[a]=0;
            for(int v=0;v<g.d;v++)if(piles[a][v])order[a][count[a]++]=v;
        }
    }
    // Return an upper bound on the best feasible total, never below best.
    // All unfinished subtrees are priced with independent column maxima.
    void expand(int a,u64 seen,u64 total,u64 &best){
        if(total+tail[a]<=best)return;
        if(a==sz||++visits>52){best=total+tail[a];return;}
        for(int r=0;r<count[a];r++){
            int b=order[a][r];
            u64 value=total+row[a][b];
            if(value+tail[a+1]<=best)break;
            u64 hit=piles[a][b],s=seen&hit;
            if(s!=hit){
                if(!s)value=total+anchor[a][b];
                else{
                    for(u64 u=hit&~seen;u;u&=u-1)value-=dif[__builtin_ctzll(u)];
                }
            }
            if(value+tail[a+1]>best)expand(a+1,seen|hit,value,best);
        }
    }
    u64 gain(){
        if(!sz)return 0;
        int j=orig[0],r=orig[1];auto&g=groups[j];
        // A_t is a raw charge. D_t is the cost for the first actual hit.
        // The same outward rounding is used on both; A_t >= D_t.
        u64 price[144],net[144];
        bool same=true;
        for(int i=0;i<n;i++){
            u64 u=cur[actualmask(g,i)][i];
            price[i]=cap::cost(r,i,u);
            net[i]=cap::cost(j,i,u);
            dif[i]=price[i]-net[i];same&=dif[i]==0;
        }
        if(same)return 0;
        tail[sz]=0;
        for(int a=sz-1;a>=0;a--){
            auto&t=groups[orig[a]];
            for(int z=0;z<count[a];z++){
                int b=order[a][z];row[a][b]=anchor[a][b]=0;
            }
            for(int i=0;i<n;i++){
                int b=t.bin[i];
                row[a][b]+=a?price[i]:net[i];anchor[a][b]+=net[i];
            }
            sort(order[a],order[a]+count[a],[&](int b,int c){return row[a][b]!=row[a][c]?row[a][b]>row[a][c]:b<c;});
            hi[a]=row[a][order[a][0]];assert(hi[a]==current(orig[a]));
            tail[a]=tail[a+1]+hi[a];
        }
        u64 best=0;visits=0;expand(0,0,0,best);
        assert(best<=tail[0]);return tail[0]-best;
    }
} pair5[2];
void init(){pair5[0].init(12,70);pair5[1].init(20,330);}
u64 gain(){return pair5[0].gain()+pair5[1].gain();}
}
