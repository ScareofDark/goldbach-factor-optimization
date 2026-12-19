// Reproduce scan.cpp by base-2^64 packing, without MPFR, modular transforms
// in the source, least-factor classification or code shared with scan.cpp.
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <gmp.h>
#ifdef NDEBUG
#error Enable assertions
#endif
#ifndef BITS
#define BITS 27
#endif
using U=uint64_t;
using W=__uint128_t;
constexpr size_t bound=size_t(1)<<BITS, length=bound/2;
static_assert(12<=BITS && BITS<=27 && GMP_NUMB_BITS==64 && sizeof(mp_limb_t)==8);
static_assert(W(164000)*164000*length<(W(1)<<64));

struct I { W lo, hi; };
// log((v+u)/(v-u)), times 2^60. Tail after z^39 < 2^-60.
I series(W u, W v) {
    assert(3*u<=v && v>0 && v<(W(1)<<28));
    W a=(u<<60)/v, b=a+1, s=0, t=1;
    for(U j=1;j<=39;j+=2) {
        s+=2*a/j;
        t+=(2*b+j-1)/j;
        a=a*u*u/(v*v);
        b=b*u*u/(v*v)+1;
    }
    return {s,t};
}
U down(size_t n) {
    static const I two=series(1,3);
    unsigned e=0;
    while((U(2)<<e)<=n) ++e;
    const U v=U(1)<<e;
    const I r=series(n-v,n+v);
    U l=(two.lo*e+r.lo)>>47, h=(two.hi*e+r.hi)>>47;
    assert(l==h && h<164000);
    return l;
}
int main(int argc,char**argv) {
    assert(argc==2);
    auto in=std::fopen(argv[1],"rb");
    assert(in);
    std::vector<bool> composite(bound);
    std::vector<U> primes;
    std::vector<mp_limb_t> a(length), b(length*2);
    for(U p=3;p<bound;p+=2) if(!composite[p]) {
        primes.push_back(p);
        a[(p-1)/2]=down(p);
        for(U n=p*p;n<bound;n+=2*p) composite[n]=true;
    }
    std::vector<mp_limb_t> floor=a;
    U tcount=0;
    for(int round=0;round<2;++round) {
        if(round) {
            std::fill(a.begin(),a.end(),0);
            for(size_t i=0;i<primes.size();++i) {
                U p=primes[i];
                if(p*p*p>=bound) break;
                for(size_t j=i+1;j<primes.size();++j) {
                    U q=primes[j];
                    if(p*q*q>=bound) break;
                    for(size_t k=j+1;k<primes.size();++k) {
                        U r=primes[k], n=p*q*r;
                        if(n>=bound || q*q*q<=n) break;
                        U &v=a[(n-1)/2];
                        assert(!v);
                        v=floor[(p-1)/2]+floor[(q-1)/2]+floor[(r-1)/2]+3;
                        assert(v<164000);
                        ++tcount;
                    }
                }
            }
        }
        mpn_sqr(b.data(),a.data(),length);
        U buf[8192];
        for(size_t i=0;i<length;) {
            size_t n=std::min(length-i,size_t(8192));
            assert(std::fread(buf,sizeof(U),n,in)==n);
            for(size_t j=0;j<n;++j) assert(buf[j]==b[i+j]);
            i+=n;
        }
        printf("matched %zu %s coefficients\n",length,round?"one-mark":"prime");
        std::fflush(stdout);
    }
    assert(std::fgetc(in)==EOF && std::feof(in));
    std::fclose(in);
    printf("odd primes %zu one-mark triples %llu\n",primes.size(),(unsigned long long)tcount);
}
