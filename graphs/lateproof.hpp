// Included inside namespace proof after Q, Cell, err and rate.
using Shift=array<array<int64_t,96>,2>;
struct Split{
    int count=0;
    Cell cost[2];
    vector<Shift> add[2];
    void read(const char*name){
        ifstream f(name);f>>count;assert(f&&0<count&&count<=1000);
        for(auto &row:cost)for(auto &x:row){f>>x;assert(x<=H);}
        for(int i=0;i<96;i++)assert(cost[0][i]+cost[1][i]>=rate[i]&&cost[0][i]+cost[1][i]<=rate[i]+1);
        for(auto &list:add){
            list.resize(count+1);
            for(int j=1;j<=count;j++)for(auto &s:list[j])for(auto &x:s){f>>x;assert(f&&abs(x)<int64_t(H));}
        }
    }
    u128 bound(const Q*W,const Q*Y)const{
        Shift X[2];
        // Average a tail only along extra digits irrelevant to both terms
        // in the corresponding mixed difference of the actual high charge.
        for(int s=0;s<2;s++){
            u64 c[4][5][4][8]={},v[5][4][8]={};
            for(int j=0;j<4;j++)for(int a=3;a>=0;a--)for(int b=2;b>=0;b--)for(int h=0;h<8;h++){
                auto &r=c[j];int i=24*a+8*b+h;
                r[a][b][h]=Y[s][96*j+i]+r[a+1][b][h]+r[a][b+1][h]-r[a+1][b+1][h];
            }
            for(int a=0;a<4;a++)for(int b=0;b<3;b++)for(int h=0;h<8;h++){
                u64 q=0;
                for(int j=0;j<4;j++){
                    int code=j|(a==3?1:0)|(b==2?2:0);
                    q+=c[code][a][b][h]*(j<2?2:1);
                }
                v[a][b][h]=q;
            }
            for(int a=0;a<4;a++)for(int b=0;b<3;b++)for(int h=0;h<8;h++){
                int i=24*a+8*b+h;
                __int128 x=(__int128)v[a][b][h]+v[a+1][b+1][h]-v[a+1][b][h]-v[a][b+1][h];
                x=(x+(x>0?5:0))/6;
                assert(-(__int128)H<=x&&x<=(__int128)H);
                X[0][s][i]=(int64_t)W[s][i];X[1][s][i]=(int64_t)x;
            }
        }
        u128 best[2]={~u128(0),~u128(0)},extra[2]={};
        for(int side=0;side<2;side++)for(size_t j=0;j<add[side].size();j++){
            u128 val=0,mx=0;
            long long z[96];
            for(int i=0;i<96;i++){
                int64_t a=max<int64_t>(0,X[side][0][i]+add[side][j][0][i]);
                int64_t b=max<int64_t>(0,X[side][1][i]+add[side][j][1][i]);
                z[i]=a-b;
                val+=(u128)max(a,b)*cost[side][i];
                mx=max(mx,(u128)max(a,b)*err[i]);
            }
            if(!j){
                for(int i:lower_order)if(z[i])
                  for(int q:upper_targets[i])if((z[i]<0&&z[q]>0)||(z[i]>0&&z[q]<0)){
                    long long u=min(abs(z[i]),abs(z[q]));
                    assert(val>=(u128)u*cost[side][i]);val-=(u128)u*cost[side][i];
                    if(z[i]<0)u=-u;
                    z[i]-=u;z[q]+=u;
                    if(!z[i])break;
                  }
            }
            if(val+mx<best[side]){best[side]=val+mx;extra[side]=mx;}
        }
        return best[0]+best[1]-min(extra[0],extra[1]);
    }
};
Split split;
