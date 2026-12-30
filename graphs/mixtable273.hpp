// Joint 2 & 3 compression for the entire enlarged candidate family.
using I128=__int128_t;
using Dense=array<array<array<u64,8>,4>,5>;
Q loearly;
Cell lolate;
void loadlower(){
    const char *path=getenv("LOW_MODEL");
    if(!path)return;
    ifstream f(path);assert(f&&tables[0].parts==4);
    for(int j=0;j<384;j++){f>>loearly[j];assert(f&&loearly[j]<=tables[0].fee[j]);}
    for(int j=0;j<96;j++){f>>lolate[j];assert(f&&lolate[j]<=rate[j]);}
}
u64 pooled(){
    static u64 mass[9][144][8],bins[144][8];
    Dense bank[4]{};
    for(int z=0;z<n;z++){
        u64 Y[3]={u64(depcount[z]),u64(rowcount[z]),u64(colcount[z])};
        u64 q[3];
        for(int p=0;p<3;p++)q[p]=max(S,Y[p]*surv[2+p][z])-S;
        u64 p2[3]={surv[0][z],max(S,2*surv[0][z])-S,S};
        u64 p3[3]={2*surv[1][z],max(S,3*surv[1][z])-S,2*S};
        for(int h=0;h<8;h++){
            u64 a=w[z];
            for(int p=0;p<3;p++)a=ceildiv((u128)a*((h&(4>>p))?S:q[p]),S*Y[p]);
            for(int u=0;u<3;u++){
                u64 b=ceildiv((u128)a*p2[u],S);
                for(int v=0;v<3;v++)mass[u*3+v][z][h]=ceildiv((u128)b*p3[v],2*S);
            }
        }
    }
    for(int a=3;a>=0;a--)for(int b=2;b>=0;b--){
        int d=(2<<a)*(b==0?1:b==1?3:9),sat=(a==3)+2*(b==2);
        for(int j=0;j<4;j++){
            if((j&sat)!=j){bank[j][a][b]=bank[j&sat][a][b];continue;}
            auto &v=bank[j][a][b];
            auto &arr=mass[3*(a<3?0:1+(j&1))+(b<2?0:1+(j>>1))];
            memset(bins,0,d*8*sizeof(u64));
            for(int z=0;z<n;z++){
                int r=x[z]%d;
                for(int h=0;h<8;h++)bins[r][h]+=arr[z][h];
            }
            for(int r=0;r<d;r++)for(int h=0;h<8;h++)v[h]=max(v[h],bins[r][h]);
        }
    }
// Joint prices for adaptive early and fixed late stages. Each table
// has 4x96 entries for the 2-adic and 3-adic first extra rank flags.
    // C is an upper bound on each cylinder, before differencing.
    I128 vals[2][4][96];
    for(int j=0;j<4;j++){
        Dense &C=bank[j];
        Dense R=C;
        for(int a=3;a>=0;a--)for(int b=2;b>=0;b--)for(int h=0;h<8;h++)
            R[a][b][h]=max({R[a][b][h],R[a+1][b][h],R[a][b+1][h]});
        for(int a=1;a<4;a++)for(int b=1;b<3;b++)for(int h=0;h<8;h++){
            u64 z=R[a-1][b][h]+R[a][b-1][h];
            R[a][b][h]=max(R[a][b][h],z-min(z,R[a-1][b-1][h]));
        }
        for(int i=0;i<96;i++){
            int h=i%8,b=i/8%3,a=i/24;
            auto diff=[&](const Dense& v){
                return I128(v[a][b][h])+v[a+1][b+1][h]-v[a+1][b][h]-v[a][b+1][h];
            };
            vals[0][j][i]=diff(C);vals[1][j][i]=diff(R);
            assert(vals[1][j][i]>=0);
        }
    }
    I128 total=0,extra=0,all=0,marge=0;
    for(int h=0;h<8;h++){
        I128 a0=0,a1=0,e0=0,e1=0;
        for(int i=h;i<96;i+=8){
            I128 v=0,y=0;
            for(int j=0;j<4;j++){
                int k=96*j+i;
                u64 upper=tables[0].fee[k],lower=loearly[k];
                a0+=vals[0][j][i]*(vals[0][j][i]<0?lower:upper);
                a1+=vals[1][j][i]*upper;
                v=max(v,vals[0][j][i]);y=max(y,vals[1][j][i]);
            }
            e0=max(e0,v*err[i]);e1=max(e1,y*err[i]);
            // Late mass not yet split into masks. Give each cell its
            // worst coefficient. Unsaturated dimensions are averaged.
            if(rate[i]){
                int sat=(i>=72)+2*(i/8%3==2);
                auto common=[&](int z){
                   I128 mx=0;
                   for(int p=0;p<4;p++)if((p&sat)==p){
                       I128 t=0;
                       for(int a=0;a<4;a++)t+=max(I128(0),vals[z][(a&~sat)|p][i])*(a<2?2:1);
                       mx=max(mx,t);
                   }
                   return (mx+5)/6;
                };
                a0+=common(0)*rate[i];a1+=common(1)*rate[i];
            }
        }
        total+=min(a0,a1);
        extra=max(extra,a0<=a1?e0:e1);
        all+=a1;marge=max(marge,e1);
    }
    I128 upper=min(total+extra,all+marge);
    assert(upper>=0&&u128(upper)<u128(H)*S*8);
    return ceildiv(u128(upper),S);
}
