// Support function for integral collision certificates. Only used to choose parameters.
inline pair<double,int> hitupper(int s,double h,double u,double lm,double a){
 double w=1.e100;int t=s;
 auto take=[&](int j){
  double v=.5*a*(j-1)+(j>s?(1+h)/j+lm*j:u+1./j);
  if(v<w){w=v;t=max(j,s);}
 };
 int j=a>0?min(s,max(1,trial(1,2/a))):s;
 take(j);
 if(s<64){
  int k=max(s+1,trial(h+1,1/(lm+.5*a)));
  take(k);
 }
 return {w,t};
}
