// Split the integration in upper273.cpp into the four extra-rank masks.
#define main old_upper273_main
#include "../upper273.cpp"
#undef main
void maskreport(){
    vector<W> z(X.size());
    A.bin.finish(1,X.size(),z);
    constexpr U highunit=1000000000000000000ULL;
    W sum=0;U err=0;
    cout<<highunit<<" "<<A.L<<" "<<A.R<<" 1 0\n";
    for(int mask=0;mask<4;mask++){
        W cells[96]={};U count[96]={};
        for(int i=0;i<(int)X.size();i++){
            auto f=X[i];U den=462*f.x;
            U da=f.x%16?1:2*(int(f.x%32==0)==(mask&1));
            U db=f.x%9?(mask&2?1:2):3*(int(f.x%27==0)==(mask>>1));
            if(!da||!db) continue;
            U pi=up(W(F)*16*da*db,den);
            count[f.c]=plusc(count[f.c],U(W(F)*16*da*db/den)*f.cnt);
            W a=z[i]*pi;assert(a/pi==z[i]&&cells[f.c]<=~W(0)-a);
            cells[f.c]+=a;
        }
        int i=0;
        for(int a=1;a<=4;a++)for(int b=0;b<=2;b++)
        for(int c=0;c<=1;c++)for(int d=0;d<=1;d++)for(int e=0;e<=1;e++,i++){
            int wt2[]={4,2,1,1},wt3[]={6,2,1};
            int e2[]={1,2,3,mask&1?6:4},e3[]={2,4,mask&2?9:6};
            U m=wt2[a-1]*wt3[b]*(c?1:4)*(d?1:6)*(e?1:10);
            U num=e2[a-1]*e3[b]*(c?9:4)*(d?13:6)*(e?21:10);
            U dtotal=upq(W(F)*m*num*(mask&2?1:2),GRID*2*4*6*10*6ULL);
            assert(dtotal>=count[i]);
            W loss=W(A.full)*(dtotal-count[i])+W(A.full-A.bin.amount)*count[i];
            U s=upq(W(upq(cells[i]+loss,F))*highunit,F);
            err+=upq(W(upq(loss,F))*highunit,F);
            sum+=s;
            cout<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<e<<" "<<s<<" 0\n";
        }
    }
    cerr<<setprecision(16)<<"weight="<<A.full*1.L/F<<" error="<<err*1.L/highunit<<" joint including error="<<sum*1.L/highunit<<endl;
}
int main(int argc,char**argv){
    assert(argc==2);
    A.qmin=103;A.qmax=5002;A.stride=1;
    switch(argv[1][0]){
    case 'A':A.L=300000000;A.R=2400000000ULL;A.xcut=2000000;A.xpow=465000;break;
    case 'B':A.L=2400000000ULL;A.R=24000000000ULL;A.xcut=760000;A.xpow=140000;break;
    case 'C':A.L=24000000000ULL;A.R=100000000000ULL;A.xcut=235000;A.xpow=25000;break;
    default:abort();
    }
    A.init(997);A.run("mid.params");assert(A.used==A.seen);
    maskreport();
}
