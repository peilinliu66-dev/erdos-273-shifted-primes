// A deterministic selection rule shared by blocktag and tagtail.
// Compile with -DTAGCAP=1 to use variable u bounds. The default keeps
// the original cutoff, including all u up to the global limit.
static inline U tagcap(int q,U n){
#if TAGCAP == 1
    if(q<=251)
        return n<=50000?2400:n<=400000?1200:n<=2500000?600:n<=8000000?180:54;
    return n<=25000?1500:n<=250000?750:n<=1300000?420:n<=5000000?150:48;
#else
    return UINT64_MAX;
#endif
}
