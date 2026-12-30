// Orbits and inclusion-minimal uncovered sets modulo 144 for Erdos 273.
// Coordinates within each parity are i=(x-s)/2 mod 8, j=x mod 9.
#include <bits/stdc++.h>
using namespace std;
using Col=uint8_t;using Board=array<Col,9>;using Shape=array<Board,2>;
vector<array<Col,256>> perms;
int mass(const Board&b){int y=0;for(auto x:b)y+=__builtin_popcount(x);return y;}
int mass(const Shape&s){return mass(s[0])+mass(s[1]);}
void init(){
 for(int n=0;n<128;n++){
   array<Col,256>p{};
   for(int i=0;i<8;i++){
     int j=i;
     for(int k=0;k<3;k++)if((n>>((1<<k)-1+(i%(1<<k))))&1)j^=1<<k;
     p[1<<i]=1<<j;
   }
   for(int i=1;i<256;i++)p[i]=p[i&-i]|p[i&(i-1)];
   perms.push_back(p);
 }
}
map<Board,Board>memo;
Board canon(const Board&b){
 auto it=memo.find(b);if(it!=memo.end())return it->second;
 Board best=b;
 for(auto &p:perms){
   array<array<Col,3>,3>a;
   for(int i=0;i<3;i++){
     for(int j=0;j<3;j++)a[i][j]=p[b[i*3+j]];
     sort(a[i].begin(),a[i].end());
   }
   sort(a.begin(),a.end());
   Board x;memcpy(x.data(),a.data(),9);
   best=min(best,x);
 }
 return memo[b]=best;
}
Shape canon(Shape b){
 b[0]=canon(b[0]);b[1]=canon(b[1]);if(b[1]<b[0])swap(b[0],b[1]);return b;
}
bool triple(int a,int b,int c){
 return a&&b&&c&&(a|b|c)==7&&__builtin_popcount(a|b)>1&&__builtin_popcount(b|c)>1&&__builtin_popcount(c|a)>1;
}
map<pair<Board,Board>,bool>known;
bool leq(const Board&a,const Board&b){
 if(a==b)return true;
 if(mass(a)>=mass(b))return false;
 auto [it,q]=known.emplace(make_pair(a,b),false);if(!q)return it->second;
 for(auto &p:perms){
   int fits[3]={};
   for(int i=0;i<3;i++){
     for(int j=0;j<3;j++){
       int ok[3]={};
       for(int r=0;r<3;r++){
         auto z=p[a[i*3+r]];
         for(int s=0;s<3;s++)if(!(z&~b[j*3+s]))ok[r]|=1<<s;
       }
       if(triple(ok[0],ok[1],ok[2]))fits[i]|=1<<j;
     }
     if(!fits[i])break;
   }
   if(triple(fits[0],fits[1],fits[2]))return it->second=true;
 }
 return false;
}
bool leq(const Shape&a,const Shape&b){
 if(mass(a)>mass(b))return false;
 return (leq(a[0],b[0])&&leq(a[1],b[1]))||(leq(a[0],b[1])&&leq(a[1],b[0]));
}
Shape drop(Shape S,int d,int r){
 int s=r&1;
 for(int x=r;x<144;x+=d)S[s][(x%3)*3+(x%9)/3]&=~(1<<((x/2)%8));
 return S;
}
int main(){
 init();
 Shape X;for(auto &v:X)v.fill(255);
 vector<Shape>V{X};
 for(int d:{4,6,12,16,18,36,72}){
   set<Shape>S;
   for(auto b:V)for(int r=0;r<d;r++)S.insert(canon(drop(b,d,r)));
   vector<Shape>c(S.begin(),S.end());
   sort(c.begin(),c.end(),[](const Shape&a,const Shape&b){return make_pair(mass(a),a)<make_pair(mass(b),b);});
   V.clear();
   for(auto &b:c){
      bool small=true;
      for(auto &a:V)if(leq(a,b)){small=false;break;}
      if(small)V.push_back(b);
   }
   cerr<<d<<" starts "<<S.size()<<" minima "<<V.size()<<" boards "<<memo.size()<<endl;
 }
 for(auto S:V){
   cout<<mass(S)<<" "<<mass(S[0])<<" "<<mass(S[1]);
   for(int x=0;x<144;x++)if(S[x%2][(x%3)*3+(x%9)/3]&(1<<((x/2)%8)))cout<<" "<<x;
   cout<<"\n";
 }
}

