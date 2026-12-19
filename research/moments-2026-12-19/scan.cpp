// A lower bound for A and an upper bound for D, for every even 6 <= N <= 2^BITS.
// Only odd primes and odd squarefree products p<q<r with q^3>pqr enter.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <mpfr.h>
#ifdef NDEBUG
#error Assertions are part of the verification
#endif
#ifndef BITS
#define BITS 27
#endif
using U = uint32_t;
using L = uint64_t;
using Z = __uint128_t;
constexpr U limit = U(1)<<BITS, halfN = limit/2, scale = 8192;
constexpr U P = 2013265921U, Q = 2281701377U;
constexpr L cap = 20*scale;
static_assert(12 <= BITS && BITS <= 27);
static_assert(Z(halfN)*cap*cap < Z(P)*Q);

template<U mod> U power(U a,U e) {
    L b=1;
    while(e) {
        if(e&1) b=(b*a)%mod;
        a=(L(a)*a)%mod;
        e>>=1;
    }
    return U(b);
}
template<U mod> U root() {
    for(U d=2;d<=mod/d;++d) assert(mod%d);
    assert((mod-1)%limit==0);
    U g=2;
    while(power<mod>(g,(mod-1)/2)!=mod-1) ++g;
    U r=power<mod>(g,(mod-1)/limit);
    assert(power<mod>(r,halfN)==mod-1 && power<mod>(r,limit)==1);
    return r;
}

// The odd index 2i+1 maps to i. The coefficient of N/2-1 is sought.
// The square has degree at most limit-2. No cyclic wrap is possible.
template<U mod> std::vector<U> square(const std::vector<U>& w) {
    std::vector<U> a(limit), tw(halfN);
    std::copy(w.begin(),w.end(),a.begin());
    const U r=root<mod>();
    for(bool inverse : {false,true}) {
        for(U i=1,j=0;i<limit;++i) {
            U b=halfN;
            while(b&j) {j^=b; b>>=1;}
            j^=b;
            if(i<j) std::swap(a[i],a[j]);
        }
        for(U h=1;h<limit;h*=2) {
            const U t=power<mod>(r,inverse?limit-halfN/h:halfN/h);
            tw[0]=1;
            for(U j=1;j<h;++j) tw[j]=(L(tw[j-1])*t)%mod;
            for(U k=0;k<limit;k+=2*h) {
                for(U j=0;j<h;++j) {
                    const L x=a[k+j], y=(L(tw[j])*a[k+j+h])%mod;
                    a[k+j]=U(x+y>=mod?x+y-mod:x+y);
                    a[k+j+h]=U(x>=y?x-y:x+mod-y);
                }
            }
        }
        if(!inverse) for(U& v:a) v=L(v)*v%mod;
    }
    const L inv=power<mod>(limit,mod-2);
    a.resize(halfN);
    for(U& v:a) v=v*inv%mod;
    return a;
}

std::vector<L> coefficients(const std::vector<U>& w) {
    auto a=square<P>(w), b=square<Q>(w);
    const L inv=power<Q>(P,Q-2);
    std::vector<L> out(halfN);
    for(U i=0;i<halfN;++i) {
        const L t=((L(b[i])+Q-a[i])%Q)*inv%Q;
        L z=L(P)*t+a[i];
        assert(z%P==a[i] && z%Q==b[i] && z<=L(i+1)*cap*cap);
        out[i]=z;
    }
    for(U i=0;i<halfN;++i) {
        if(i>=2048 && (i&(i+1)) && (i%8191013)!=2179) continue;
        L direct=0;
        for(U j=0;j<=i;++j) direct+=L(w[j])*w[i-j];
        assert(out[i]==direct);
    }
    return out;
}

int main(int argc, char **argv) {
    assert(argc==1 || argc==2);
    std::vector<U> sp(halfN), logp(halfN), upper(halfN);
    mpfr_t x;
    mpfr_init2(x,96);
    U primes=0, triples=0;
    for(U i=3;i<limit;i+=2) if(!sp[i/2]) {
        ++primes;
        sp[i/2]=i;
        if(i<=limit/i)
            for(U j=i*i;j<limit;j+=2*i) if(!sp[j/2]) sp[j/2]=i;
        mpfr_set_ui(x,i,MPFR_RNDN);
        mpfr_log(x,x,MPFR_RNDD);
        mpfr_mul_ui(x,x,scale,MPFR_RNDD);
        U floor=mpfr_get_ui(x,MPFR_RNDD);
        mpfr_set_ui(x,i,MPFR_RNDN);
        mpfr_log(x,x,MPFR_RNDU);
        mpfr_mul_ui(x,x,scale,MPFR_RNDU);
        assert(mpfr_get_ui(x,MPFR_RNDU)==floor+1 && floor>0 && floor<cap);
        logp[i/2]=floor;
    }
    mpfr_clear(x);
    for(U n=3;n<limit;n+=2) {
        const U p=sp[n/2], m=n/p;
        if(m==1) continue;
        const U q=sp[m/2], r=m/q;
        if(!(p<q && q<r && sp[r/2]==r && L(q)*q>L(p)*r)) continue;
        assert(L(p)*q*r==n && logp[p/2] && logp[q/2] && logp[r/2]);
        upper[n/2]=logp[p/2]+logp[q/2]+logp[r/2]+3;
        assert(upper[n/2]<=cap);
        ++triples;
    }
    sp.clear(); sp.shrink_to_fit();
    printf("limit %u scale %u primes %u triples %u\n",limit,scale,primes,triples);
    fflush(stdout);
    auto a=coefficients(logp);
    auto d=coefficients(upper);
    if(argc==2) {
        FILE *f=std::fopen(argv[1],"wbx");
        assert(f && std::fwrite(a.data(),sizeof(L),halfN,f)==halfN);
        assert(std::fwrite(d.data(),sizeof(L),halfN,f)==halfN);
        assert(std::fclose(f)==0);
    }
    U count=0,worst=2,ties=0;
    for(U i=2;i<halfN;++i) {
        assert(a[i]>0);
        if(Z(d[i])>=4*Z(a[i])) ++count;
        if(Z(d[i])*a[worst]>Z(d[worst])*a[i]) {worst=i; ties=0;}
        if(Z(d[i])*a[worst]==Z(d[worst])*a[i]) ++ties;
        if((i&(i+1))==0 && i>=2047) {
            printf("through %u tested %u nonpositive %u worst %u Dupper %llu Alower %llu ties %u\n",
                   2*i+2,i-1,count,2*worst+2,(unsigned long long)d[worst],
                   (unsigned long long)a[worst],ties);
            fflush(stdout);
        }
    }
    assert(count==0);
}
