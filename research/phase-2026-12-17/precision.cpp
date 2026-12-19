// Independent MPFR enclosure of the two specified values. All sums use fixed-point GMP integers.
// g++ -std=c++20 -O3 precision.cpp -lmpfr -lgmpxx -lgmp -o precision
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <set>
#include <vector>
#include <iostream>
#include <mpfr.h>
#include <gmpxx.h>
#ifdef NDEBUG
#error enable assertions
#endif
using namespace std;
using Z=mpz_class;
constexpr int bits=180, B=100000;
const Z S=Z(1)<<bits;
Z lower(const Z&x,const Z&y){Z t;mpz_fdiv_q(t.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());return t;}
Z upper(const Z&x,const Z&y){Z t;mpz_cdiv_q(t.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());return t;}
Z ipow(unsigned n,unsigned e){Z t;mpz_ui_pow_ui(t.get_mpz_t(),n,e);return t;}
struct Ball{
    Z lo,hi;
    Ball times(const Z&a,const Z&b)const{assert(lo>0&&a>0&&b>0);return {lower(lo*a,b),upper(hi*a,b)};}
    Ball mult(const Ball&t)const{assert(lo>0&&t.lo>0);return {lower(lo*t.lo,S),upper(hi*t.hi,S)};}
    Ball inverse()const{assert(lo>0);return {lower(S*S,hi),upper(S*S,lo)};}
};
Z endpoint(unsigned int k,bool zeta,mpfr_rnd_t mode){
    mpfr_t v;mpfr_init2(v,210);
    if(zeta)mpfr_zeta_ui(v,k,mode);
    else {mpfr_set_ui(v,k,MPFR_RNDN);mpfr_log(v,v,mode);}
    mpfr_mul_2ui(v,v,bits,mode);
    Z n;mpfr_get_z(n.get_mpz_t(),v,mode);
    mpfr_clear(v);return n;
}
Ball singular(const vector<int>&primes){
    Ball t={2*S,2*S};
    for(auto p:primes){
        if(p>B)break;
        if(p>2)t=t.times(Z(p)*(p-2),Z(p-1)*(p-1));
    }
    // For p>B divide by (1-p^-2)(1-p^-3)^2(1-p^-4)^3
    // (1-p^-5)^6(1-p^-6)^9(1-p^-7)^18(1-p^-8)^30.
    const int coeff[]={0,0,1,2,3,6,9,18,30};
    for(int k=2;k<=8;k++){
        int c=0;
        for(int j=2;j<=k;j++)if(k%j==0)c+=j*coeff[j];
        assert(c==(1<<k)-2);
        Ball a={endpoint(k,true,MPFR_RNDD),endpoint(k,true,MPFR_RNDU)};
        for(int p:primes){
            if(p>B)break;
            Z v=ipow(p,k);
            a=a.times(v-1,v);
        }
        auto inv=a.inverse();
        for(int j=0;j<coeff[k];j++)t=t.mult(inv);
    }
    // For k>=9, sum_{j|k,j<=8} j*coeff[j] <= 494 < 2^9.
    // Thus the discarded log is negative, with magnitude <= 2^10 / (8 B^8).
    Z den=ipow(B,8)*8;
    return {lower(t.lo*(den-1024),den),t.hi};
}
void work(int N,const set<int>& flips,Ball c,const vector<int>&pr){
    int x=0,h=0;
    Z a=ipow(N,249),b=ipow(N,502);
    while(ipow(x+1,1000)<=a)x++;
    while(ipow(h+1,1000)<=b)h++;
    vector<int> mu(N+1,1),D(N+1),nterms(N+1),active(N+1);
    for(int p:pr){
        if(p>N)break;
        if(p>2&&N%p==0)c=c.times(p-1,p-2);
        for(int j=p;j<=N;j+=p)mu[j]*=-1;
        if(p<=N/p)for(int j=p*p;j<=N;j+=p*p)mu[j]=0;
    }
    for(int d=1;d<=x;d++)for(int j=d;j<N;j+=d)D[j]+=mu[d];
    vector<Z> v(N+1);
    set<int> touched;
    for(int p:pr){
        if(p<=x)continue;
        if(p>N/2)break;
        Z t=endpoint(p,false,MPFR_RNDD);
        assert(endpoint(p,false,MPFR_RNDU)==t+1);
        for(int j=p*2;j<N;j+=p)if(mu[j]&&D[j]){
            int sign=D[j];
            if(p>h){
                active[j]=j/p;
                if(flips.count(j/p))sign=-sign;
            }
            v[j]+=t*sign;
            nterms[j]+=abs(sign);
        }
    }
    Z raw=0,cost=0;
    for(int j=1;j<N;j++)if(nterms[j]&&nterms[N-j]){
        int k=N-j;
        raw+=v[j]*v[k];
        // The norm of the unflipped expression is bounded by S*log(N)*|D| < 15*S*|D|.
        cost+=15*S*(abs(D[j])*nterms[k]+abs(D[k])*nterms[j])+nterms[j]*nterms[k];
        if(flips.count(active[j]))touched.insert(active[j]);
    }
    assert(raw+cost<0&&touched==flips);
    Z L=ipow(10,30);
    Z low=lower((raw-cost)*L,c.lo*N*S),high=upper((raw+cost)*L,c.hi*N*S);
    assert(high-low==1);
    cout<<"verified "<<N<<" "<<flips.size()<<" "<<low<<" "<<high<<endl;
}
int main(){
    constexpr int M=1233482;
    vector<bool> composite(M+1);
    vector<int> primes;
    for(int p=2;p<=M;p++)if(!composite[p]){
        primes.push_back(p);
        if(p<=M/p)for(int j=p*p;j<=M;j+=p)composite[j]=1;
    }
    auto c=singular(primes);
    set<int>s;
    int u;
    while(cin>>u){assert(u>0&&u<1000);s.insert(u);}
    assert(s.size()==46);
    work(843632,s,c,primes);
    work(M,{},c,primes);
}
