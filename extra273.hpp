// For states v>M we put the share of already known unit-width labels into
// Slice::fixed. All other extra labels are independent of the old assignment.
namespace extra273 {
struct Simple {
    struct Entry{u64 w; int c;};
    vector<Entry> vals;
    vector<int> head;
    u128 linear[2][160]={};
    void load(Slice& s,const string& base){
        const string name=to_string(s.q);
        int i=5;while(i<=25&&pp[i]!=s.q)i++;assert(i<=25);
#ifdef SHIFTQ_TABLE
        ifstream f(base+"extQ"+name+".aux",ios::binary);assert(f);
#else
        ifstream f(base+"extB"+name+".aux",ios::binary);assert(f);
#endif
        vector<int> order(400001,-1);int n=0;
        for(int d=2;d<=400000&&n<s.K;d+=2){
            int t=d;
            for(int j=0;j<i;j++)while(t%pp[j]==0)t/=pp[j];
            if(t==1&&good(u64(s.q)*d+1)){
                assert(s.base.test(n)==bool(d%6));
                if(s.pick==n)assert(d==12);
                order[d]=n++;
            }
        }
        head.push_back(0);
        while(f.peek()!=EOF){
            u64 id,a[160];rd(f,id);rd(f,a);
            if(id&1){
                int d=id>>1;assert(d>0&&d<=400000&&d%6==0);
                int k=order[d];assert(k>=0&&k<s.K);
                for(int c=0;c<160;c++){
                    assert(UINT64_MAX-s.fixed[k][c]>=a[c]);
                    s.fixed[k][c]+=a[c];s.cut[1][c]+=a[c];
                }
            }else{
                assert(id%12==0);
                for(int c=0;c<160;c++)if(a[c])vals.push_back({a[c],c});
                head.push_back(vals.size());
            }
        }
        ifstream h(base+"sizeB"+name+".lin");assert(h);
        for(int c=0;c<160;c++){
            string u,v,w;h>>u>>v>>w;assert(h&&w.size()<=26);
            u128 amount=0;
            for(char x:w){assert(x>='0'&&x<='9');amount=10*amount+(x-'0');}
            // units 10^-18, floor the loss from removing disqualified first powers
            amount=amount*1000/((1000-th[i])*s.q);
            int a=c/32,b=c%32/8;
            for(int k=0;k<160;k++)if(k/32>=a&&k%32/8>=b&&((k&c&7)==(c&7))){
                assert(amount<=u128(10)*S);
                linear[b!=0][k]+=amount;
            }
        }
    }
    u128 savings(const Bill273& fee)const{
        u128 saved=0;
        for(int c=0;c<160;c++){
            assert(linear[0][c]+linear[1][c]<=u128(100)*S);
            saved+=linear[0][c]*fee.P[c]+linear[1][c]*fee.M[c];
        }
        u64 loss[160][6];
        for(int c=0;c<160;c++)for(int r=0;r<6;r++)loss[c][r]=fee.M[c]-fee.W[c][r];
        for(size_t t=1;t<head.size();t++){
            u128 y[6]={};
            for(int j=head[t-1];j<head[t];j++){
                auto v=vals[j];
                for(int r=0;r<6;r++)y[r]+=u128(v.w)*loss[v.c][r];
            }
            u128 amt=*min_element(y,y+6);
            assert(saved<=~u128(0)-amt);saved+=amt;
        }
        return saved/Bank273::grid;
    }
};
}
