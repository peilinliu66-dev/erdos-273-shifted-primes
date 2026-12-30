// Split only the final summation of blocks273.cpp into four extra-rank masks.
#define main old_blocks273_main
#include "../blocks273.cpp"
#undef main

void maskreport(){
   vector<W> z(lin.begin(),lin.end());
   for(auto &ph:phases){
      U cache[1155]={};
      for(int r=0;r<1155;r++)if(ph.rem[r])for(int u=0;u<1155;u++)
         if(gcd(1+r*u,1155)==1)cache[u]+=ph.rem[r];
      for(int j=ph.len;j<(int)X.size();j++)z[j]+=cache[X[j].x%1155];
      for(auto [i,j]:zetapairs)ph.discount[i]=max(ph.discount[i],ph.discount[j]);
   }
   for(auto [i,j]:zetapairs)z[i]+=z[j];
   for(int j=0;j<(int)X.size();j++)for(auto &ph:phases){
       assert(z[j]>=ph.discount[j]);z[j]-=ph.discount[j];
   }
   constexpr U highunit=1000000000000000000ULL;
   W sum=0;U err=0;
   cout<<highunit<<" "<<M<<" 1155 "<<delta1000<<" 0\n";
   for(int mask=0;mask<4;mask++){
      W cells[96]={};U dused[96]={};
      for(int j=0;j<(int)X.size();j++){
        auto &x=X[j];
        U da=x.x%16?1:2*(int(x.x%32==0)==(mask&1));
        U db=x.x%9?(mask&2?1:2):3*(int(x.x%27==0)==(mask>>1));
        if(!da||!db)continue;
        U denom=462*x.x;
        U w=upq(W(R)*16*da*db,denom);
        dused[x.c]=checked(dused[x.c],flq(W(R)*16*da*db,denom)*x.cnt);
        W a=z[j]*w;
        assert(a/w==z[j]&&cells[x.c]<=~W(0)-a);
        cells[x.c]+=a;
      }
      int i=0;
      for(int a=1;a<=4;a++)for(int b=0;b<=2;b++)
      for(int c=0;c<=1;c++)for(int d=0;d<=1;d++)for(int e=0;e<=1;e++,i++){
         int wt2[]={4,2,1,1},wt3[]={6,2,1};
         int e2[]={1,2,3,mask&1?6:4},e3[]={2,4,mask&2?9:6};
         U m=wt2[a-1]*wt3[b]*(c?1:4)*(d?1:6)*(e?1:10);
         U num=e2[a-1]*e3[b]*(c?9:4)*(d?13:6)*(e?21:10);
         U dtotal=upq(W(R)*m*num*(mask&2?1:2),GRID*2*4*6*10*6ULL);
         assert(dtotal>=dused[i]);
         W loss=W(aTot)*(dtotal-dused[i]);
         U s=upq(W(upq(cells[i]+loss,ONE))*highunit,R);
         err+=upq(W(upq(loss,ONE))*highunit,R);
         sum+=s;
         cout<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<e<<" "<<s<<" 0\n";
      }
   }
   cerr<<setprecision(13)<<"aTot="<<aTot*1./ONE<<" eval="<<raw.ntest<<" tail="<<(double)err/highunit<<" total="<<(double)sum/highunit<<endl;
}
int main(){
 M=300000000;
 delta1000=320;fast=0;
 init();lin.resize(X.size());U seen=0;
 auto t=clock();int k=0;
 for(int q:primes)if(q>=103&&q<5003){
    Run f(q);f.build();f.load(false);f.cost();seen+=f.A.size();k++;
    if(k%25==0)cerr<<q<<" "<<seen<<" "<<1.*(clock()-t)/CLOCKS_PER_SEC<<"s"<<endl;
 }
 maskreport();cerr<<"n="<<seen<<" secs="<<(clock()-t)*1./CLOCKS_PER_SEC<<endl;
}
