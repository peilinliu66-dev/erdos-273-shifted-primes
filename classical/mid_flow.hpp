// Included inside namespace late by near_fft.hpp in middle-interval builds.
struct MidFlow {
 U meta[4]{};
 vector<U> stream;
 void init(string s){
  check(s.size()>4&&s.substr(s.size()-4)==".dat");
  ifstream in(s.substr(0,s.size()-4)+".stream",ios::binary);
  in.read((char*)meta,sizeof meta);check(bool(in));
  stream.resize(meta[0]+meta[1]);in.read((char*)stream.data(),8*stream.size());
  check(bool(in));
 }
 void subtract(const Group& grp,int count,vector<double>& v)const{
  int width=1;
  for(auto& a:grp.axes)width*=a.p;
  vector<int> residue(width,-1);
  for(int i=1;i<width;i++)residue[i]=grp.index(i);
  int length=min(count,int(meta[3]));
  vector<U> raw(size_t(grp.N)*length);
  const U* l=stream.data();const U* end=l+stream.size();
  while(l<end){
   U x=*l++;int r=residue[(x>>8)%width],n=int(x&255);
   const U* next=l+n;
   if(r>=0){
    auto v=raw.data()+size_t(r)*length;
    for(;l<next;++l){
     U t=*l;int j=int(t&255);if(j>=length)continue;
     v[j]+=t>>8;
    }
   }else l=next;
  }
  check(l==end);
  double negative=0;
  for(int i=0;i<grp.N;i++)for(int k=0;k<length;k++){
   auto& x=v[size_t(i)*count+k];
   x-=ldexp(double(raw[size_t(i)*length+k]),-58);
   if(x<0){negative=max(negative,-x);x=0;}
  }
  if(negative>1e-12){
   cerr<<"angle mismatch "<<negative<<" modulus "<<width<<endl;
   throw runtime_error("incorrect subtraction");
  }
 }
};
static MidFlow mid_flow;
