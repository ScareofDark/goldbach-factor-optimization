// Exact convolution scan of the true squarefree cofactor weights on all even targets.
// g++ -std=c++20 -O3 -fopenmp actual.cpp -lmpfr -lgmpxx -lgmp -o actual
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <numeric>
#include <vector>
#include <utility>
#include <array>
#include <gmpxx.h>
#include <mpfr.h>
#include <omp.h>
#ifdef NDEBUG
#error enable assertions
#endif
using namespace std;
using Z=__int128_t;
using J=long long;
constexpr J BASE=10000000000000000LL,U=1<<20;
#ifdef WIDE
constexpr int T=1<<25;
constexpr int P=2013265921, Q=469762049, R=1811939329;
constexpr int generator(int p){return p==P?31:(p==Q?3:13);}
#else
constexpr int T=4194304;
constexpr int P=998244353, Q=469762049, R=167772161;
constexpr int generator(int){return 3;}
#endif
constexpr Z MOD=Z(P)*Q*R;
J fit(Z v){assert(-(Z(1)<<62)<v&&v<(Z(1)<<62));return J(v);}
J powm(J a,J e,J p){
    J b=1;
    for(a%=p;e>0;e>>=1,a=a*a%p)if(e&1)b=b*a%p;
    return b;
}
void checkmod(int p){
    for(int i=2;i<=p/i;i++)assert(p%i);
    int g=generator(p);
    assert((p-1)%(2*T)==0&&powm(g,p-1,p)==1&&powm(g,(p-1)/2,p)==p-1);
}
template<int p> void ntt(vector<int>&x,bool inv){
    int n=x.size();
    assert((n&(n-1))==0&&(p-1)%n==0);
    for(int i=1,j=0;i<n;i++){
        int k=n>>1;
        while(j&k){j^=k;k>>=1;}
        j^=k;
        if(j>i)swap(x[i],x[j]);
    }
    vector<int> roots(n/2);
    for(int h=1;h<n;h*=2){
        J w=powm(generator(p),(p-1)/(2*h),p);
        if(inv)w=powm(w,p-2,p);
        roots[0]=1;
        for(int i=1;i<h;i++)roots[i]=w*roots[i-1]%p;
        for(int i=0;i<n;i+=2*h)for(int j=0;j<h;j++){
            int a=x[i+j],b=J(roots[j])*x[i+j+h]%p;
            x[i+j]=(J(a)+b>=p?J(a)+b-p:J(a)+b);
            x[i+j+h]=(a>=b?a-b:a-b+p);
        }
    }
    if(inv){
        J v=powm(n,p-2,p);
        for(auto&t:x)t=v*t%p;
    }
}
template<int p> vector<int> square(const vector<J>&c){
    int n=1;
    while(n<2*int(c.size())-1)n*=2;
    vector<int>x(n);
    for(int i=0;i<int(c.size());i++)x[i]=(c[i]%p+p)%p;
    ntt<p>(x,false);
    for(auto&t:x)t=J(t)*t%p;
    ntt<p>(x,true);
    return x;
}
Z crt(int u,int v,int w){
    static const J qinv=powm(P,Q-2,Q),rinv=powm(J(P)*Q,R-2,R);
    J t=((J(v)-u)%Q+Q)*qinv%Q;
    J a=J(P)*t+u;
    J b=((J(w)-a%R)+R)*rinv%R;
    Z z=Z(P)*Q*b+a;
    assert(z>=0&&z<MOD&&z%P==u&&z%Q==v&&z%R==w);
    return z>MOD/2?z-MOD:z;
}
bool below(int x,int n){
    mpz_class a,b;
    mpz_ui_pow_ui(a.get_mpz_t(),x,1000);
    mpz_ui_pow_ui(b.get_mpz_t(),n,249);
    return a<=b;
}
int main(){
    for(int p:{P,Q,R})checkmod(p);
    vector<int> mu(T+1,1),primes,least(T+1);
    vector<J> logval(T+1);
    J base=2*BASE;
    mpfr_t l,h;
    mpfr_inits2(128,l,h,(mpfr_ptr)0);
    for(int p=2;p<=T;p++)if(!least[p]){
        primes.push_back(p);
        for(int i=p;i<=T;i+=p){
            if(!least[i])least[i]=p;
            mu[i]*=-1;
        }
        if(p<=T/p)for(int i=p*p;i<=T;i+=p*p)mu[i]=0;
        mpfr_set_ui(l,p,MPFR_RNDN);
        mpfr_log(h,l,MPFR_RNDU);mpfr_log(l,l,MPFR_RNDD);
        mpfr_mul_ui(l,l,U,MPFR_RNDD);mpfr_mul_ui(h,h,U,MPFR_RNDU);
        logval[p]=mpfr_get_ui(l,MPFR_RNDD);
        assert(mpfr_get_ui(h,MPFR_RNDU)==(unsigned long)(logval[p]+1));
        if(p>2)base=fit(Z(base)*p*(p-2)/(J(p-1)*(p-1)));
    }
    mpfr_clears(l,h,(mpfr_ptr)0);
    base=fit(Z(base)*(T-1)/T);
    vector<J> singular(T+1,base);
    for(int p:primes)if(p>2)for(int i=p;i<=T;i+=p)
        singular[i]=fit(Z(singular[i])*(p-1)/(p-2));
    double start=omp_get_wtime();
    vector<pair<J,int>> best;
    int lo=4,total=0;
    for(int x=1;lo<=T;x++){
        int left=lo,right=T+1;
        while(right-left>1){
            int mid=(left+right)/2;
            if(below(x+1,mid))right=mid;else left=mid;
        }
        int hi=left/2*2;
        assert(below(x,lo)&&!below(x+1,hi)&&hi>=lo);
        if(hi<T)assert(below(x+1,hi+2));
        vector<int>D(hi);
        for(int j=1;j<=x;j++)if(mu[j])
            for(int i=j;i<hi;i+=j)D[i]+=mu[j];
        Z energy=0,noise=0;
        vector<J> c(hi);
        for(int n=4;n<hi;n++){
            if(!mu[n]||!D[n]||least[n]==n)continue;
            J y=0,t=0;
            for(int i=n;i>1;i/=least[i]){
                int p=least[i];
                if(p>x){y+=logval[p];t++;}
            }
            c[n]=fit(Z(y)*D[n]);
            J delta=fit(Z(t)*abs(D[n]));
            energy+=Z(c[n])*c[n];noise+=Z(delta)*delta;
        }
        assert(energy<MOD/2&&noise<MOD/2);
        Z err=(energy+U-1)/U+(U+1)*noise;
        vector<int>a,b,d;
        #pragma omp parallel sections num_threads(3)
        {
            #pragma omp section
            a=square<P>(c);
            #pragma omp section
            b=square<Q>(c);
            #pragma omp section
            d=square<R>(c);
        }
        pair<J,int> peak={-1000000000,0};
        for(int n=lo;n<=hi;n+=2){
            Z z=crt(a[n],b[n],d[n]);
            assert(-energy<=z&&z<=energy);
            if(n==lo||n==hi||n==1233482||n==843632||n<=2500){
                Z direct=0;
                for(int i=1;i<n;i++)direct+=Z(c[i])*c[n-i];
                assert(z==direct);
            }
            Z den=Z(singular[n])*n*U*U/BASE;
            assert(den>0);
            J loss=fit(((err-z)*100000000+den-1)/den);
            peak=max(peak,make_pair(loss,-n));
            if(loss>83000000)best.emplace_back(loss,-n);
            total++;
        }
        printf("block %d %d %d %d %lld %.3f\n",x,lo,hi,-peak.second,peak.first,omp_get_wtime()-start);
        fflush(stdout);
        lo=hi+2;
    }
    assert(total==T/2-1);
    sort(best.rbegin(),best.rend());
    for(auto [v,n]:best)printf("near %d %lld\n",-n,v);
    printf("done %d %zu %.3f\n",total,best.size(),omp_get_wtime()-start);
}
