// Add charging primes beyond the middle interval. Requires namespace md from mid_base.cpp.
namespace md {
void extend_schedule(const string& file,int last){
 vector<array<int,3>> s;int p,n,d;ifstream in(file);while(in>>p>>n>>d)s.push_back({p,n,d});
 ck(!s.empty()&&last>=5003&&last<=400000);
 vector<bool> ok(last+1,true);
 for(int i=2;i*i<=last;i++)if(ok[i])for(int j=i*i;j<=last;j+=i)ok[j]=false;
 for(int p=5003;p<=last;p+=2)if(ok[p]){
  auto it=s.rbegin();while((*it)[0]>p)++it;
  int n=(*it)[1],d=(*it)[2];
  ck(n>=d&&n<=2*d&&n<=2000&&p*d>n);
  auto& x=primes.emplace_back(PData{p,n,d});
  x.coeff[0][0]=W(F)*(p*d-n)/(p*d);x.high[0][0]=x.coeff[0][0]+1;
  W u=W(F)*n*(p-1),v=W(d)*p;
  for(int e=1;e<=E;e++){
   if(v<=u)v*=p;
   int a=e+1,k=0;while((2<<k)<=a)k++;
   for(int b=0;b<=1;b++){
    int wt=b?2*a-(2<<k):(2<<k)-a;
    U floorv=v<=u?U(u*wt/(v*a)):0;
    for(int t=0;t<=e;t++){
     x.coeff[t][k+b]+=floorv;x.high[t][k+b]+=floorv+(wt>0);
    }
   }
  }
 }
}

Mark high_marks(int q,int n,int d){
 Mark m;
 for(int k=0;k<=K;k++){
  U den=U(n)<<k,h=U(n-d)*(q-1),w=U(W(F)*n/(U(d)*q));
  int t=h/den;U r=h%den;
  m[k]={t,U(W(w)*(den-r)/den),U(W(w)*r/den)};
 }
 return m;
}
} // namespace md
