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
    // Rounding before differencing is upward at every cylinder.
    I128 total=0;
    for(int code=0;code<=4;code++){
        Dense& C=bank[min(3,code)]; // Copy to repair for nonnegative weights.
        Dense R=C;
        for(int a=3;a>=0;a--)for(int b=2;b>=0;b--)for(int h=0;h<8;h++)
            R[a][b][h]=max({R[a][b][h],R[a+1][b][h],R[a][b+1][h]});
        for(int a=1;a<4;a++)for(int b=1;b<3;b++)for(int h=0;h<8;h++){
            u64 old=R[a-1][b][h]+R[a][b-1][h];
            R[a][b][h]=max(R[a][b][h],old-min(old,R[a-1][b-1][h]));
        }
        I128 a0[8]={},a1[8]={},e0[8]={},e1[8]={};
        for(int i=0;i<96;i++){
            int h=i%8,b=i/8%3,a=i/24;
            auto difference=[&](const Dense& v){
                return I128(v[a][b][h])+v[a+1][b+1][h]-v[a+1][b][h]-v[a][b+1][h];
            };
            I128 v=difference(C),y=difference(R);
            assert(y>=0);
            u64 upper=(code==4)?rate[i]:tables[0].fee[code*96+i];
            u64 lower=(code==4)?lolate[i]:loearly[code*96+i];
            a0[h]+=v*(v<0?lower:upper);a1[h]+=y*upper;
            if(code==4){
                e0[h]=max(e0[h],v*err[i]);
                e1[h]=max(e1[h],y*err[i]);
            }
        }
        I128 pick=0,extra=0,all=0,marge=0;
        for(int h=0;h<8;h++){
            pick+=min(a0[h],a1[h]);
            extra=max(extra,a0[h]<=a1[h]?e0[h]:e1[h]);
            all+=a1[h];marge=max(marge,e1[h]);
        }
        total+=min(pick+extra,all+marge);
    }
    assert(total>=0&&u128(total)<u128(H)*S*8);
    return ceildiv(u128(total),S);
}
