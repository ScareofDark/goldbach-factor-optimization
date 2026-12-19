// Verification of the true weight by two half-length polynomial squares.
// No MPFR. No shared source with actual.cpp. The primes here are different.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <utility>
#include <array>
#include <vector>
#include <gmpxx.h>
#include <omp.h>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using I=long long;
using Z=__int128_t;
constexpr int endN=1<<25;
constexpr I unit=1<<18,base=10000000000000000LL;
constexpr int a1=1107296257,a2=1711276033,a3=2113929217;
I small(Z t){assert(-(Z(1)<<62)<t&&t<(Z(1)<<62));return I(t);}
struct Bounds{Z a,b;};
Bounds logstep(I x,I y){
    assert(0<=3*x&&3*x<=y&&y<=2*endN);
    Z a=(Z(1)<<62)*x/y,b=a+1,l=0,h=1;
    for(int j=1;j<50;j+=2){
        l+=2*a/j;h+=(2*b+j-1)/j;
        a=a*x*x/(y*y);
        b=b*x*x/(y*y)+1;
    }
    return {l,h};
}
int logger(int n){
    int i=0;
    while((1<<(i+1))<=n)i++;
    static const auto two=logstep(1,3);
    auto t=logstep(n-(1<<i),n+(1<<i));
    Z l=(t.a+two.a*i)>>44,h=(t.b+two.b*i)>>44;
    assert(l==h&&h>0&&h<5000000);
    return int(h)+1;
}
bool inside(int n,int power){
    mpz_class u,v;
    mpz_ui_pow_ui(u.get_mpz_t(),n,249);
    mpz_ui_pow_ui(v.get_mpz_t(),power,1000);
    return v<=u;
}
template<int p> int power(I a,int e){
    I result=1;
    for(;e;e>>=1){
        if(e&1)result=result*a%p;
        a=a*a%p;
    }
    return int(result);
}
template<int p> int add(int a,int b){return a>=p-b?a-(p-b):a+b;}
template<int p> int sub(int a,int b){return a>=b?a-b:(p-b)+a;}
template<int p> int mul(int a,int b){return I(a)*b%p;}
template<int p> void verifyPrime(){
    for(int n=2;n<=p/n;n++)assert(p%n!=0);
    assert((p-1)%endN==0&&power<p>(5,(p-1)/2)==p-1);
}
// Decimation in frequency going forward, in time going backward.
template<int p> vector<int> even(const vector<int>&c){
    int n=1;
    while(n<int(c.size()))n*=2;
    vector<int> a(n),b(n),w(n);
    for(int i=0;i<int(c.size());i++){
        int val=c[i]%p;
        if(val<0)val+=p;
        (i%2?b:a)[i/2]=val;
    }
    int root=power<p>(5,(p-1)/n);
    w[0]=1;
    for(int i=1;i<n;i++)w[i]=mul<p>(w[i-1],root);
    assert(w[n/2]==p-1);
    for(int h=n/2;h;h/=2){
        int step=n/(2*h);
        for(int i=0;i<n;i+=2*h)for(int j=0;j<h;j++){
            int k=i+j,t=w[j*step];
            int u=a[k],v=a[k+h],x=b[k],y=b[k+h];
            a[k]=add<p>(u,v);b[k]=add<p>(x,y);
            a[k+h]=mul<p>(sub<p>(u,v),t);b[k+h]=mul<p>(sub<p>(x,y),t);
        }
    }
    int rev=0;
    for(int i=0;i<n;i++){
        a[i]=add<p>(mul<p>(a[i],a[i]),mul<p>(w[rev],mul<p>(b[i],b[i])));
        int bit=n/2;
        while(bit&&(bit&rev)){rev-=bit;bit/=2;}
        rev+=bit;
    }
    for(int h=1;h<n;h*=2){
        int step=n/(2*h);
        for(int i=0;i<n;i+=2*h)for(int j=0;j<h;j++){
            int k=i+j,t=w[(n-j*step)&(n-1)];
            int u=a[k],v=mul<p>(a[k+h],t);
            a[k]=add<p>(u,v);a[k+h]=sub<p>(u,v);
        }
    }
    int inv=power<p>(n,p-2);
    for(auto&v:a)v=mul<p>(v,inv);
    return a;
}
constexpr Z product=Z(a1)*a2*a3;
template<int p> Z part(int x){
    static const int inv=power<p>((product/p)%p,p-2);
    return (product/p)*mul<p>(inv,x);
}
Z recover(int x,int y,int z){
    Z r=(part<a1>(x)+part<a2>(y)+part<a3>(z))%product;
    assert(r%a1==x&&r%a2==y&&r%a3==z);
    return r>product/2?r-product:r;
}
int main(){
    verifyPrime<a1>();verifyPrime<a2>();verifyPrime<a3>();
    double t=omp_get_wtime();
    vector<int> sp(endN+1),lg(endN+1),pr;
    I c0=2*base;
    for(int i=2;i<=endN;i++){
        if(!sp[i]){sp[i]=i;pr.push_back(i);lg[i]=logger(i);}
        for(int f:pr){
            if(f>sp[i]||f>endN/i)break;
            sp[f*i]=f;
        }
    }
    for(auto it=pr.rbegin();it!=pr.rend();++it){
        I p=*it;
        if(p!=2)c0=small(Z(c0)*p*(p-2)/((p-1)*(p-1)));
    }
    c0=small(Z(c0)*(endN-1)/endN);
    vector<I> den(endN+1);
    for(int i=2;i<=endN;i+=2){
        I s=c0;
        for(int j=i;j>1;){
            I p=sp[j];
            if(p!=2)s=small(Z(s)*(p-1)/(p-2));
            do{j/=p;}while(j%p==0);
        }
        den[i]=s;
    }
    // Factor directly. For n with least prime > 74 the truncated divisor sum is 1.
    assert(!inside(endN,75));
    vector<int> big(endN+1);
    vector<signed char> mu(endN+1),cnt(endN+1),ds(endN+1);
    mu[1]=1;
    for(int i=2;i<=endN;i++){
        int p=sp[i],r=i/p;
        if(r%p==0||!mu[r])continue;
        mu[i]=-mu[r];
        big[i]=big[r]+lg[p];
        cnt[i]=cnt[r]+1;
        if(r==1){big[i]=lg[i];cnt[i]=1;}
    }
    int total=0;
    pair<I,int> other={0,0};
    for(int x=1,lo=4;lo<=endN;x++){
        int hi=lo;
        if(inside(endN,x+1)){
            int u=endN/2,v=lo/2;
            while(u-v>1){
                int m=(u+v)/2;
                if(inside(2*m,x+1))u=m;else v=m;
            }
            hi=v*2;
        }else hi=endN;
        assert(inside(lo,x)&&!inside(hi,x+1)&&hi>=lo);
        if(hi<endN)assert(inside(hi+2,x+1));
        if(mu[x])for(int i=x;i<=endN;i+=x)ds[i]+=mu[x];
        if(x>1&&sp[x]==x)for(int i=x;i<=endN;i+=x)if(mu[i]){big[i]-=lg[x];cnt[i]--;}
        vector<int> seq(hi);
        Z E=0,D=0;
        for(int i=4;i<hi;i++)if(mu[i]&&i!=sp[i]&&ds[i]){
            I v=I(ds[i])*big[i],e=abs(int(ds[i]))*cnt[i];
            assert(abs(v)<(1<<30)&&e>=0);
            seq[i]=v;
            E+=Z(v)*v;D+=e*e;
        }
        Z error=(E+unit-1)/unit+(unit+1)*D;
        assert(E*2<product);
        array<vector<int>,3> arr;
        #pragma omp parallel sections num_threads(3)
        {
            #pragma omp section
            arr[0]=even<a1>(seq);
            #pragma omp section
            arr[1]=even<a2>(seq);
            #pragma omp section
            arr[2]=even<a3>(seq);
        }
        I worst=-1000000000;
        int where=0;
        for(int i=lo/2;i<=hi/2;i++){
            int n=i+i;
            Z val=recover(arr[0][i],arr[1][i],arr[2][i]);
            assert(-E<=val&&val<=E);
            if(n<=2048||n==1233482||i==(hi+lo)/4){
                Z raw=0;
                for(int j=1;j<n;j++)raw+=Z(seq[j])*seq[n-j];
                assert(raw==val);
            }
            Z norm=Z(n)*den[n]*unit*unit/base;
            assert(norm>0);
            I loss=small(((error-val)*100000000+norm-1)/norm);
            if(loss>worst){worst=loss;where=n;}
            if(n!=1233482){
                other=max(other,make_pair(loss,-n));
                assert(loss<84470000);
            }
            total++;
        }
        printf("segment %d %d %d %d %lld %.3f\n",x,lo,hi,where,worst,omp_get_wtime()-t);
        fflush(stdout);
        lo=hi+2;
    }
    assert(total==16777215);
    printf("pass %d %d %lld %.3f\n",total,-other.second,other.first,omp_get_wtime()-t);
}
