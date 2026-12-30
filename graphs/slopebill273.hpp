// Piecewise linear fixed-distortion parity certificate, with unconditional transfer rows.
// Both charges use the same enlarged pool at every pure leaf.
namespace parbill {
constexpr int K=64*21;
constexpr u64 FEE=6*fast::L,QD=1ull<<27,QP=1ull<<24;
alignas(64) static int matrix[1280][K];
static u64 fees[160],error[160],sums[1280];
static bool ready=false;
static u64 sub[5][1280];
void init(){
    const char *model=getenv("LOW_MODEL");assert(model);
    string path(model);auto slash=path.find_last_of('/');
    path=slash==string::npos?"":path.substr(0,slash+1);
    ifstream f(path+"slope273.tbl"),g(path+"credit273.fee");
    int n;u64 cap;f>>n>>cap;assert(f&&n==64&&cap==2000000000);
    u64 gross=0;
    for(int c=0;c<160;c++){
        g>>fees[c]>>error[c];assert(g&&fees[c]<=300*S&&error[c]<=100*S);
        u64 v0=0;
        for(int i=8*c;i<8*c+8;i++){
            for(int&v:matrix[i]){f>>v;assert(f&&v>=0&&v<=(int)QP);sums[i]+=v;}
            assert(u128(sums[i])*S<=u128(fees[c])*QP);
            v0=max(v0,sums[i]);
        }
        gross+=v0;
    }
    assert(gross<(1ull<<34));ready=true;
}
// Use signed dot products, summing complete label blocks. The sum of
// absolute contributions over all labels is < 2^63 by init and finish.
template<int N>
inline u64 gain(const int *ids,const int *delta,int used,int start){
    alignas(64) int64_t totals[N]={};
    for(int k=0;k<used;k++){
        int d=delta[k];const auto*row=matrix[ids[k]]+start;
        for(int j=0;j<N;j++)totals[j]+=int64_t(d)*row[j];
    }
    u64 s=0;
    for(int j=0;j<N;j++)s+=abs(totals[j]);
    return s;
}
static int blocks[5]={0,84,168,336,672};
template<int N>
bool consume(int *ids,int *delta,int used,int start,u64 &loss,u64 need){
    // The fixed l1 debit for this block equals sum_j |d_j| * blockmass_j.
    u64 total=0;
    for(int i=0;i<used;i++)total+=u64(abs(delta[i]))*sub[start==0?0:start==84?1:start==168?2:start==336?3:4][ids[i]];
    u64 correction=gain<N>(ids,delta,used,start);
    assert(correction<=total);
    loss+=(total-correction)/2;
    return loss>=need;
}
bool prove(const Volume&C0,const Volume&C1,u64 low){
    if(low>limit)return false;
    if(!ready){
        init();
        for(int j=0;j<5;j++)for(int c=0;c<1280;c++)
            sub[j][c]=accumulate(matrix[c]+blocks[j],matrix[c]+(j==4?K:blocks[j+1]),0ull);
    }
    auto pos=[](const Volume& C,int a,int b,int h){
        u64 u=C[a][b][h]+C[a+1][b+1][h],v=C[a+1][b][h]+C[a][b+1][h];
        return u>v?u-v:0ull;
    };
    u128 sum=0,err=0;
    int used=0,ids[320],delta[320];
    u64 budget[2]={0,0};
    for(int a=0;a<5;a++)for(int b=0;b<4;b++)for(int h=0;h<8;h++){
        int c=(4*a+b)*8+h;
        u64 s=pos(C0,a,b,h),t=pos(C1,a,b,h),m=max(s,t);
        assert(m<2*FEE);
        sum+=u128(m)*fees[c];err=max(err,u128(m)*error[c]);
        if(s==t)continue;
        const u64 knots[9]={0,1,2,4,8,16,32,48,64};
        u64 diff=(s>t?s-t:t-s)*64;
        int j=0;while(diff>knots[j+1]*m)j++;
        assert(j<8);
        u64 den=(knots[j+1]-knots[j])*(FEE/QD);
        auto push=[&](int h,u64 a){
            if(!a||h==0)return;
            u64 z=a/den;if(!z)return;
            assert(z<(1ull<<29));int i=8*c+h-1;
            ids[used]=i;delta[used++]=s>t?int(z):-int(z);
            budget[s>t]+=sums[i]*z;
        };
        push(j,m*knots[j+1]-diff);push(j+1,diff-m*knots[j]);
    }
    u64 price=ceildiv((sum+err)*1000,FEE);
    if(price<=limit-low)return true;
    u64 need=ceildiv(u128(price-(limit-low))*QP*QD,H);
    if(need>min(budget[0],budget[1]))return false;
    u64 loss=0;
    return consume<84>(ids,delta,used,0,loss,need) ||
           consume<84>(ids,delta,used,84,loss,need) ||
           consume<168>(ids,delta,used,168,loss,need) ||
           consume<336>(ids,delta,used,336,loss,need) ||
           consume<672>(ids,delta,used,672,loss,need);
}
bool test(u64 low){
    Volume C[2]{};
    for(int a=0;a<5;a++)for(int b=0;b<4;b++){
        int t=4*a+b;
        u64 z=(a==4?1:2)*(b==3?1:3);
        for(int j=0;j<fast::D[t];j++){
            auto&v=C[j&1][a][b];
            for(int h=0;h<8;h++)v[h]=max(v[h],fast::bins[t][j][h]*z);
        }
    }
    return prove(C[0],C[1],low);
}
}
