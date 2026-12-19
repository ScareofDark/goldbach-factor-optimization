// Positive definite minorants for the shared sign model. Compile with assertions.
// g++ -O3 -std=c++20 -fopenmp range.cpp -lmpfr -lgmpxx -lgmp -o range
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <vector>
#include <gmpxx.h>
#include <mpfr.h>
#include <omp.h>
#ifdef NDEBUG
#error assertions are required
#endif
using namespace std;
using I=int64_t;
using W=__int128_t;
constexpr I S=1LL<<16, BASE=1000000000000000LL;
constexpr int MAX=6000000;
I narrow(W x){assert(x>-(W(1)<<62) && x<(W(1)<<62)); return I(x);}
int cutoff(int n,int k){
    int guess=pow(double(n),k/1000.);
    mpz_class x,y;
    mpz_ui_pow_ui(x.get_mpz_t(),n,k);
    auto ok=[&](int j){mpz_ui_pow_ui(y.get_mpz_t(),j,1000);return y<=x;};
    while(!ok(guess))--guess;
    while(ok(guess+1))++guess;
    return guess;
}
struct Point {int total=0,p=0,delta=0,high=0;};
struct Part {int low,high,index;};
struct Edge {int a,b;I w;};
struct Table{
    int limit;
    vector<int> primes,lg,mu,D;
    vector<I> den;
    vector<Point> c;
    vector<int> support;
    Table(int m):limit(m),lg(m+1),mu(m+1,1),D(m+1),den(m+1),c(m+1){
        vector<bool> isp(m+1,true);
        I base=2*BASE;
        mpfr_t a,b;
        mpfr_inits2(100,a,b,(mpfr_ptr)0);
        for(int p=2;p<=m;++p)if(isp[p]){
            primes.push_back(p);
            for(int j=p;j<=m;j+=p)mu[j]*=-1;
            if(p<=m/p) {
                for(int j=p*p;j<=m;j+=p)isp[j]=false;
                for(int j=p*p;j<=m;j+=p*p)mu[j]=0;
            }
            if(p>2)base=narrow(W(base)*p*(p-2)/(I(p-1)*(p-1)));
            mpfr_set_ui(a,p,MPFR_RNDN);
            mpfr_log(b,a,MPFR_RNDU);
            mpfr_log(a,a,MPFR_RNDD);
            mpfr_mul_ui(a,a,S,MPFR_RNDD);
            mpfr_mul_ui(b,b,S,MPFR_RNDU);
            lg[p]=mpfr_get_ui(a,MPFR_RNDD);
            assert(mpfr_get_ui(b,MPFR_RNDU)==unsigned(lg[p]+1));
        }
        mpfr_clears(a,b,(mpfr_ptr)0);
        base=narrow(W(base)*(m-1)/m);
        fill(den.begin(),den.end(),base);
        for(int p:primes)if(p>2)for(int j=p;j<=m;j+=p)
            den[j]=narrow(W(den[j])*(p-1)/(p-2));
    }
    void prepare(int X,int m){
        fill(D.begin(),D.begin()+m+1,0);
        fill(c.begin(),c.begin()+m+1,Point{});
        support.clear();
        for(int t=1;t<=X;t++)if(mu[t])for(int n=t;n<=m;n+=t)D[n]+=mu[t];
        for(int p:primes){
            if(p<=X)continue;
            if(p>m/(X+1))break;
            for(int n=p*(X+1);n<=m;n+=p)if(mu[n] && D[n]){
                Point &x=c[n];
                assert(D[n]==D[n/p] && n/p%p && abs(D[n])<64);
                I t=I(x.total)+D[n]*lg[p];
                assert(abs(t)<(1LL<<30));
                x.total=int(t);
                x.p=p;
                x.high=abs(D[n])*lg[p];
                x.delta+=abs(D[n]);
            }
        }
        for(int n=1;n<=m/2;n++)if(c[n].p)support.push_back(n);
    }
};
struct Block{
    int n;
    vector<I>K;
    vector<int>idx;
    vector<array<double,4>> v;
    vector<double>d,w;
    int passes=0;
    explicit Block(vector<int> ids):n(int(ids.size())+1),K(n*n),idx(move(ids)),v(n),d(n),w(n){}
    I &k(int i,int j){return K[n*i+j];}
    void add(int i,int j,I x){
        assert(i!=j && i<n && j<n);
        k(i,j)=k(j,i)=narrow(W(k(i,j))+x);
    }
    void init(){
        for(int i=0;i<n;i++){
            double a=0;
            for(int j=0;j<n;j++)a+=abs(double(k(i,j)));
            w[i]=max(a,double(S*S));
            int z=i?idx[i-1]:0;
            v[i]={k(i,0)>0?-1.:1.,.02*((z*37)%19-9),.03*((z*67)%13-6),.04*((z*5)%11-5)};
        }
    }
    void iterate(int rounds){
        // No floating-point number here is evidence of positivity.
        for(;passes<=rounds;passes++)for(int i=0;i<n;i++){
            array<double,4> x{};
            for(int j=0;j<n;j++){
                if(k(i,j)==0)continue;
                double t=k(i,j);
                for(int u=0;u<4;u++)x[u]+=t*v[j][u];
            }
            if(passes==rounds)d[i]=-inner_product(x.begin(),x.end(),v[i].begin(),0.);
            else{
                double h=sqrt(inner_product(x.begin(),x.end(),x.begin(),0.));
                if(h)for(int u=0;u<4;u++)v[i][u]=-x[u]/h;
            }
        }
    }
    bool verify(const vector<I>&diag) const{
        // Round an approximate multiplier, then charge an explicit row penalty.
        constexpr int B=45;
        constexpr I R=I(1)<<B;
        const int m=n;
        vector<I>A=K;
        for(int i=0;i<m;i++)A[i*m+i]=diag[i];
        for(int h=0;h<m;h++){
            I p=A[h*m+h];
            if(p<=0)return false;
            I mag=0;
            for(int i=h+1;i<m;i++)mag=max(mag,abs(A[i*m+h]));
            const I penalty=(2+(mag>>B))*(m-h-1);
            for(int i=h+1;i<m;i++){
                I *row=&A[i*m];
                I u=row[h];
                if(u){
                    W z=W(u)*R/p;
                    if(z<=-(W(1)<<61) || z>=(W(1)<<61))return false;
                    I mult=z;
                    for(int j=h+1;j<=i;j++){
                        W v=W(row[j])-((W(mult)*A[j*m+h])>>B);
                        if(v<=-(W(1)<<62)||v>=(W(1)<<62))return false;
                        row[j]=I(v);
                    }
                }
                if(row[i]<=penalty)return false;
                row[i]-=penalty;
            }
        }
        return true;
    }
};
struct Result{int N=0,vars=0,blocks=0,big=0,pass=-1,loss=0,raw=0;vector<I> diag;};
Result one(const Table &t,int N,int H,int permille,bool save){
    assert(I(H+1)*(H+1)>N);
    Result res; res.N=N;
    W C=0,E=0,original=0;
    int cap=N/(H+1)+1;
    vector<int> act(cap),ids(cap),pos(cap);
    vector<I>lin(cap);
    vector<Edge>edges;
    auto part=[&](int n,const Point &x)->Part{
        if(x.p<=H)return {x.total,0,0};
        int id=n/x.p;
        assert(id>1 && id<cap);
        act[id]=1;
        return {x.total-(x.total>0?x.high:-x.high),x.high,id};
    };
    for(int n:t.support){
        if(n>N/2)break;
        int m=N-n;
        const Point &b=t.c[m];
        if(!b.p)continue;
        const Point &a=t.c[n];int f=(n==m?1:2);
        auto x=part(n,a),y=part(m,b);
        original+=W(f)*a.total*b.total;
        E+=W(f)*(I(abs(a.total))*b.delta+I(abs(b.total))*a.delta+I(a.delta)*b.delta);
        C+=W(f)*x.low*y.low;
        if(x.index)lin[x.index]=narrow(W(lin[x.index])+I(x.high)*y.low);
        if(n!=m && y.index)lin[y.index]=narrow(W(lin[y.index])+I(y.high)*x.low);
        if(x.high && y.high){
            if(x.index==y.index)C+=W(f)*x.high*y.high;
            else edges.push_back({x.index,y.index,I(x.high)*y.high});
        }
    }
    map<int,vector<int>> groups;
    for(int i=1;i<cap;i++)if(act[i])groups[gcd(i,N)].push_back(i);
    vector<Block> blocks;
    for(auto &[g,group]:groups){
        res.vars+=group.size();res.big=max(res.big,int(group.size()));
        int r=0;
        for(int i:group){ids[i]=blocks.size();pos[i]=++r;}
        blocks.emplace_back(group);
        Block &b=blocks.back();
        for(int i:group)b.add(0,pos[i],lin[i]);
    }
    for(auto e:edges){
        assert(ids[e.a]==ids[e.b]);
        blocks[ids[e.a]].add(pos[e.a],pos[e.b],e.w);
    }
    res.blocks=blocks.size();
    for(auto &b:blocks)b.init();
    // Budget in squared-log integer units, using a lower bound for N times singular series.
    W den=W(N)*t.den[N]*S*S/BASE;
    assert(den>0);
    W upper=C-E+den*permille/1000;
    res.raw=int((-original*1000000)/den);
    if(blocks.empty()){
        res.loss=int(((E-C)*1000000+den-1)/den);
        if(upper>0)res.pass=0;
        return res;
    }
    for(int round:{2,5,11,25,60,145,340}){
        double weight=0.,cost=0.;
        for(auto &b:blocks){
            b.iterate(round);
            weight+=accumulate(b.w.begin(),b.w.end(),0.);
            cost+=accumulate(b.d.begin(),b.d.end(),0.);
        }
        double slack=(double(upper)-cost)/weight;
        if(!(slack>0))continue;
        double extra=min(.10,slack*.96);
        W sum=0; bool ok=true;
        if(save)res.diag.clear();
        for(auto &b:blocks){
            vector<I>d(b.n);
            for(int i=0;i<b.n;i++){
                double x=b.d[i]+extra*b.w[i];
                assert(abs(x)<4.e18);
                d[i]=I(x);
                sum+=d[i];
            }
            if(!b.verify(d)){ok=false;break;}
            if(save)res.diag.insert(res.diag.end(),d.begin(),d.end());
        }
        if(ok && sum<upper){
            res.pass=round;
            res.loss=int(((sum+E-C)*1000000+den-1)/den);
            return res;
        }
    }
    res.diag.clear();
    return res;
}
int main(int argc,char **argv){
    if(argc<6 || argc>7)return 2;
    int lo=atoi(argv[1]),hi=atoi(argv[2]),step=atoi(argv[3]),goal=atoi(argv[4]),threads=atoi(argv[5]);
    bool save=argc==7;
    assert(lo>=4 && lo%2==0 && step>0 && step%2==0 && lo<=hi && hi<=MAX && hi%2==0 && threads>0 && goal>0 && goal<=3000);
    FILE *f=save?fopen(argv[6],"wb"):nullptr;
    assert(!save||f);
    double start=omp_get_wtime();
    Table t(hi);
    vector<int> height(hi+1);
    for(int n=lo;n<=hi;){
        int h=cutoff(n,502),end=min(hi,int(pow(double(h+1),1000./502)));
        while(end>n && cutoff(end,502)>h) --end;
        while(end<hi && cutoff(end+1,502)==h) ++end;
        assert(cutoff(end,502)==h);
        fill(height.begin()+n,height.begin()+end+1,h);
        n=end+1;
    }
    int total=0,bad=0;
    printf("start %d %d %d %d %d\n",lo,hi,step,goal,threads);
    for(int n=lo;n<=hi;){
        int X=cutoff(n,249),end=n;
        int next=min(hi,int(pow(double(X+1),1000./249)));
        while(next>n && cutoff(next,249)>X)--next;
        while(next<hi && cutoff(next+1,249)==X)++next;
        end=n+(next-n)/step*step;
        assert(cutoff(end,249)==X);
        t.prepare(X,end);
        for(int from=n;from<=end;){
            int len=min(5000,(end-from)/step+1);
            vector<Result> r(len);
            #pragma omp parallel for schedule(dynamic,4) num_threads(threads)
            for(int j=0;j<len;j++)r[j]=one(t,from+j*step,height[from+j*step],goal,save);
            int worst=-100000000,at=0,peak=0,raw=-10000000,nraw=0,big=0,fail=0;
            long long sum=0,passes=0;
            for(const auto &x:r){
                total++;
                if(x.pass<0){printf("failed %d %d %d\n",x.N,x.vars,x.raw);bad++;fail++;}
                else{
                    if(x.loss>worst){at=x.N;worst=x.loss;}
                    sum+=x.loss;passes+=x.pass;
                }
                if(x.raw>raw){nraw=x.N;raw=x.raw;}
                peak=max(peak,x.vars);big=max(big,x.big);
                if(save){
                    I header[]={x.N,x.pass,x.loss,x.vars,x.blocks,I(x.diag.size())};
                    assert(fwrite(header,sizeof(I),6,f)==6);
                    if(!x.diag.empty())assert(fwrite(x.diag.data(),sizeof(I),x.diag.size(),f)==x.diag.size());
                }
            }
            printf("range %d %d %d %d %d %d %d %d %d %d %d %lld %lld %.3f\n",from,r.back().N,X,len,fail,peak,big,at,worst,nraw,raw,sum,passes,omp_get_wtime()-start);
            fflush(stdout);
            from+=step*len;
        }
        n=end+step;
    }
    if(f)assert(fclose(f)==0);
    assert(total==(hi-lo)/step+1);
    printf("done %d %d %.3f\n",total,bad,omp_get_wtime()-start);
    return bad?1:0;
}
