// A local bridge cannot distinguish a join from loss of one or more
// repeat units. A repeated anchor farther out in the fragment is enough
// to abstain. Check either orientation, including cross-mate words.
inline bool distinct_words(V seq){
    constexpr uint32_t mask=(1u<<24)-1;
    std::array<uint32_t,1024> keys;
    size_t n=0;
    uint32_t f=0,r=0;
    unsigned valid=0;
    for(char c:seq){
        unsigned x=short_join::base(c);
        if(x>3){valid=f=r=0;continue;}
        f=((f<<2)|x)&mask;
        r=(r>>2)|((3-x)<<22);
        if(++valid>=12){
            require(n<keys.size(),"unexpected fragment length");
            keys[n++]=std::min(f,r);
        }
    }
    std::sort(keys.begin(),keys.begin()+n);
    return std::adjacent_find(keys.begin(),keys.begin()+n)==keys.begin()+n;
}
