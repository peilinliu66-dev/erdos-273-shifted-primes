// Lower bounds for one step of the common adaptive rank law.
// a is any lower bound on the enlarged active width in units 1/b.
// If exact==true the same fraction is also its exact value.
struct ShiftQ {
    static constexpr u64 unit=1000000000000ULL;
    u64 delta,q,constant=0;
    int i;
    ShiftQ(int step):i(step){
        if(i<5)return;
        q=pp[i];delta=(unit/1000)*th[i];
        for(int j=25;j>i;--j)
            constant+=ce(u128(constant+unit)*1000,(1000-th[j])*(pp[j]-1));
    }
    u64 positive(u64 mass,u64 power,u64 a,u64 b)const{
        u64 lo=u128(a)*unit>=u128(b)*delta?delta:fl(u128(a)*unit,b);
        return (u128(mass)*(q-1)*unit)/(u128(power)*q*(unit-lo));
    }
    u64 zero(u64 mass,u64 v,u64 a=0,u64 b=1,bool exact=false)const{
        u64 effective=delta;
        if(exact && u128(a)*unit<u128(b)*delta){
            u64 hi=ce(u128(a)*unit,b),nu=1;
            assert(v%2==0);v/=2;
            for(int h=0;h<i&&v>1;h++){
                int steps=1;
                while(v%pp[h]==0){v/=pp[h];steps++;}
                nu*=steps;
            }
            assert(v==1);
            if(u128(nu)*constant<=u128(unit-hi)*(q-1))effective=hi;
        }
        u64 m=q*(unit-effective);
        return fl(u128(mass)*(m-unit),m);
    }
};
