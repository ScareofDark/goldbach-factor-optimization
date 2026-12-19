// Different construction. No MPFR and no floating-point arithmetic in verification.
// Input stream: one batch of proposed block diagonals from range.cpp.
// g++ -std=c++20 -O3 -fopenmp independent.cpp -lgmpxx -lgmp -o independent
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <numeric>
#include <utility>
#include <vector>
#include <gmpxx.h>
#include <omp.h>
#ifdef NDEBUG
#error assertions are required
#endif
using namespace std;
using Z=__int128_t;
using J=int64_t;
constexpr J U=65536, R=100000000000000000LL;
J small(Z x){
    assert(-(Z(1)<<62)<x && x<(Z(1)<<62));
    return J(x);
}
struct Interval{Z l,h;};
Interval series(int a,int b){
    assert(a>=0 && a*3<=b);
    Z lo=(Z(1)<<60)*a/b,hi=lo+1,s=0,t=1;
    for(int k=1;k<=45;k+=2){
        s+=2*lo/k;
        t+=(2*hi+k-1)/k;
        lo=lo*a*a/(J(b)*b);
        hi=hi*a*a/(J(b)*b)+1;
    }
    // The discarded positive tail is <= 9/(4*47*3^47) < 2^-60.
    return {s,t};
}
int logarithm(int p){
    static const auto base=series(1,3);
    int v=1,j=0;
    while(v+v<=p){v+=v;j++;}
    auto x=series(p-v,p+v);
    Z a=(x.l+j*base.l)>>(60-16),b=(x.h+j*base.h)>>(60-16);
    assert(a==b && a>0 && a<1200000);
    return int(a);
}
bool powerle(int x,int u,int n,int v){
    mpz_class a,b;
    mpz_ui_pow_ui(a.get_mpz_t(),x,u);mpz_ui_pow_ui(b.get_mpz_t(),n,v);
    return a<=b;
}
int cutoff(int n,int exp){
    int a=0,b=n;
    while(b-a>1){
        int t=(a+b)/2;
        if(powerle(t,1000,n,exp))a=t;else b=t;
    }
    return a;
}
struct Entry {int total=0,prime=0,term=0,error=0;};
struct Sieve {
    vector<int> least,lg,active;
    vector<Entry> v;
    J prod;
    Sieve(int top):least(top+1),lg(top+1),v(top+1),prod(2*R){
        for(int p=2;p<=top;p++)if(least[p]==0){
            for(int i=p;i<=top;i+=p)if(!least[i])least[i]=p;
            lg[p]=logarithm(p);
            if(p>2)prod=small(Z(prod)*p*(p-2)/(J(p-1)*(p-1)));
        }
        prod=small(Z(prod)*(top-1)/top);
    }
    J singular(int n)const{
        J res=prod;
        while(n>1){
            int p=least[n];if(p>2)res=small(Z(res)*(p-1)/(p-2));
            do{n/=p;}while(n%p==0);
        }
        return res;
    }
    void prep(int x,int last){
        active.clear();
        fill(v.begin(),v.begin()+last+1,Entry{});
        for(int n=4;n<=last;n++){
            if(least[n]==n)continue;
            int m=n,num=1,p=0,k=0,val=0;
            int ds[128]={1};
            while(m!=1){
                p=least[m];m/=p;
                if(m%p==0)break;
                if(p>x){k++;val+=lg[p];continue;}
                int stop=num;
                for(int z=0;z<stop;z++)if(abs(ds[z])*p<=x){
                    assert(num<128);ds[num++]=-ds[z]*p;
                }
            }
            if(m!=1 || !k)continue;
            int d=0;
            for(int z=0;z<num;z++)d+=ds[z]>0?1:-1;
            if(!d)continue;
            assert(abs(d)<64 && J(val)*abs(d)<(1LL<<30));
            v[n]={val*d,p,lg[p]*d,abs(d)*k};
            active.push_back(n);
        }
    }
};
struct Record {
    int n,h;
    J a[6];
    vector<J> d;
};
struct Arc {int i,j;J u;};
void ldl(vector<J>&a,int m){
    // In contrast to the proposer the shared anchor is eliminated first.
    for(int k=0;k<m;k++){
        J p=a[m*k+k];
        assert(p>0);
        for(int i=k+1;i<m;i++){
            J *r=a.data()+i*m;
            if(r[k]){
                for(int j=k+1;j<=i;j++){
                    Z prod=Z(r[k])*a[m*j+k];
                    // C++ truncates toward zero. Each entry has error < 1.
                    r[j]=small(Z(r[j])-prod/p);
                }
            }
            r[i]-=m-k-1;
        }
    }
}
J verify(const Record&r,const Sieve &s,int budget){
    int n=r.n,h=r.h,L=n/(h+1)+1;
    assert(J(h+1)*(h+1)>n);
    vector<J> lin(L);
    vector<unsigned char> flag(L);
    vector<Arc> arcs;
    Z cost=0,radius=0;
    for(int t:s.active){
        if(t>=n)break;
        const Entry &a=s.v[t],&b=s.v[n-t];
        if(!b.total)continue;
        int x=a.prime>h?a.term:0;
        int y=b.prime>h?b.term:0;
        cost+=Z(a.total-x)*(b.total-y);
        radius+=Z(abs(a.total))*b.error+Z(a.error)*(abs(b.total)+b.error);
        if(!x)continue;
        int i=t/a.prime;
        assert(i>1 && i<L);
        flag[i]=1;
        lin[i]=small(Z(lin[i])+J(abs(x))*(b.total-y));
        if(y){
            int j=(n-t)/b.prime;
            assert(j>1 && j<L);
            if(i==j)cost+=Z(abs(x))*abs(y);
            else if(i>j)arcs.push_back({i,j,J(abs(x))*abs(y)});
        }
    }
    vector<pair<int,int>> index;
    for(int i=0;i<L;i++)if(flag[i])index.emplace_back(gcd(i,n),i);
    sort(index.begin(),index.end());
    assert(J(index.size())==r.a[3]);
    vector<int> cls(L,-1),off(L,-1),sizes;
    vector<vector<J>> A;
    int b=0,ptr=0;
    while(b<int(index.size())){
        int e=b+1;
        while(e<int(index.size()) && index[e].first==index[b].first)e++;
        int len=e-b+1;
        vector<J>K(len*len);
        assert(ptr+len<=int(r.d.size()));
        for(int j=0;j<len;j++){
            J d=r.d[ptr++];
            assert(d>0 && d<(J(1)<<62));
            int pos=j?len-j:0;
            K[len*pos+pos]=d;cost-=d;
        }
        for(int j=b;j<e;j++){
            int i=index[j].second;
            cls[i]=A.size();off[i]=e-j;
            K[len*off[i]]=lin[i];
        }
        sizes.push_back(len);A.push_back(move(K));b=e;
    }
    assert(ptr==int(r.d.size()) && J(A.size())==r.a[4]);
    for(auto e:arcs){
        int id=cls[e.i];assert(id==cls[e.j] && id>=0 && off[e.j]>off[e.i]);
        J &v=A[id][sizes[id]*off[e.j]+off[e.i]];
        v=small(Z(v)+e.u);
    }
    for(int g=0;g<int(A.size());g++)ldl(A[g],sizes[g]);
    Z den=Z(s.singular(n))*n*U*U/R;
    assert(den>0 && (cost-radius)*1000+den*budget>0);
    J loss=small(((radius-cost)*1000000+den-1)/den);
    assert(loss<=r.a[2]+1);
    return loss;
}
int main(int argc,char **argv){
    assert(argc==7);
    int lo=atoi(argv[1]),hi=atoi(argv[2]),step=atoi(argv[3]),budget=atoi(argv[4]),threads=atoi(argv[5]);
    assert(lo>=4 && hi>=lo && hi<=6000000 && lo%2==0 && hi%2==0 && step>0 && step%2==0 && budget>0 && budget<=3000 && threads>0);
    FILE *input=fopen(argv[6],"rb");assert(input);
    double start=omp_get_wtime();
    Sieve s(hi);
    int checked=0,worst=-100000000,at=0;
    printf("inputs %d %d %d %d %d\n",lo,hi,step,budget,threads);
    for(int from=lo;from<=hi;){
        int x=cutoff(from,249);
        int low=from,up=hi+1;
        while(up-low>1){
            int t=low+(up-low)/2;
            if(powerle(x+1,1000,t,249))up=t;else low=t;
        }
        s.prep(x,low);
        int h=cutoff(from,502),nexth=from;
        while(from<=low){
            int len=min(5000,(low-from)/step+1);
            vector<Record> r(len);
            for(int j=0;j<len;j++){
                auto &v=r[j];
                v.n=from+step*j;
                if(v.n>=nexth){
                    h=cutoff(v.n,502);
                    int a=v.n,b=low+1;
                    while(b-a>1){
                        int t=(a+b)/2;
                        if(powerle(h+1,1000,t,502))b=t;else a=t;
                    }
                    nexth=b;
                }
                v.h=h;
                assert(fread(v.a,sizeof(J),6,input)==6);
                assert(v.a[0]==v.n && v.a[1]>=0 && v.a[5]>=0 && v.a[5]<=2*h+2);
                v.d.resize(v.a[5]);
                if(v.a[5])assert(fread(v.d.data(),sizeof(J),v.d.size(),input)==v.d.size());
            }
            vector<J> val(len);
            #pragma omp parallel for schedule(dynamic,4) num_threads(threads)
            for(int i=0;i<len;i++)val[i]=verify(r[i],s,budget);
            int j=max_element(val.begin(),val.end())-val.begin();
            if(val[j]>worst){at=r[j].n;worst=val[j];}
            printf("checked %d %d %d %d %lld %.3f\n",from,r.back().n,len,r[j].n,(long long)val[j],omp_get_wtime()-start);
            fflush(stdout);
            checked+=len;
            from+=step*len;
        }
    }
    assert(fgetc(input)==EOF && !ferror(input));fclose(input);
    assert(checked==(hi-lo)/step+1);
    printf("passed %d %d %d %.3f\n",checked,at,worst,omp_get_wtime()-start);
    return 0;
}
