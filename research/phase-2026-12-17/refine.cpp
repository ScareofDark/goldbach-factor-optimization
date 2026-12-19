// Select all records too weak to compare with the existing binary optimum.
// Compile twice (the second time with -DCHECK). Neither mode uses the other
// matrix implementation. The output contains exactly the selected records.
#define main old_entry_unused
#ifdef CHECK
#include "independent.cpp"
#else
#include "range.cpp"
#endif
#undef main
using Int64 = int64_t;
constexpr int target=914, trigger=914882;
int main(int argc,char**argv){
    assert(argc==6);
    const int lo=atoi(argv[1]),hi=atoi(argv[2]),threads=atoi(argv[3]);
    assert(lo>0&&lo%2==0&&hi%2==0&&lo<=hi&&hi<=4194304&&threads>0);
    FILE*f=fopen(argv[4],"rb");
    assert(f);
    vector<int> selected;
    for(int n=lo;n<=hi;n+=2){
        Int64 buf[6];
        assert(fread(buf,8,6,f)==6);
        assert(buf[0]==n&&buf[1]>=0&&buf[2]<=930000&&buf[5]>=0&&buf[5]<=6000);
        assert(fseek(f,buf[5]*8,SEEK_CUR)==0);
        if(buf[2]>=trigger)selected.push_back(n);
    }
    assert(fgetc(f)==EOF&&!ferror(f));fclose(f);
    const double st=omp_get_wtime();
    printf("select %d %d %zu\n",lo,hi,selected.size());fflush(stdout);
#ifdef CHECK
    Sieve s(hi);
    f=fopen(argv[5],"rb");
#else
    Table s(hi);
    f=fopen(argv[5],"wb");
#endif
    assert(f);
    int fails=0,done=0,peak=-100000000,at=0;
    int oldx=-1;
    for(size_t i=0;i<selected.size();){
        const int x=cutoff(selected[i],249);
        size_t j=i+1;
        while(j<selected.size()&&j<i+5000&&cutoff(selected[j],249)==x)++j;
        if(x!=oldx){
            size_t last=j;
            while(last<selected.size()&&cutoff(selected[last],249)==x)++last;
#ifdef CHECK
            s.prep(x,selected[last-1]);
#else
            s.prepare(x,selected[last-1]);
#endif
            oldx=x;
        }
        int len=int(j-i);
#ifdef CHECK
        vector<Record> items(len);
        vector<J> scores(len);
        for(int k=0;k<len;k++){
            auto&r=items[k];
            assert(fread(r.a,8,6,f)==6);
            r.n=selected[i+k];r.h=cutoff(r.n,502);
            assert(r.a[0]==r.n&&r.a[5]>=0&&r.a[5]<=2*r.h+2);
            r.d.resize(r.a[5]);
            if(r.a[5])assert(fread(r.d.data(),8,r.d.size(),f)==r.d.size());
            if(r.a[1]<0)assert(r.d.empty());
        }
        #pragma omp parallel for num_threads(threads) schedule(dynamic,4)
        for(int k=0;k<len;k++)
            if(items[k].a[1]>=0)scores[k]=verify(items[k],s,target);
        for(int k=0;k<len;k++){
            const auto&r=items[k];
            if(r.a[1]<0){printf("miss %d\n",r.n);fails++;}
            else if(scores[k]>peak){peak=scores[k];at=r.n;}
        }
#else
        vector<Result> items(len);
        #pragma omp parallel for num_threads(threads) schedule(dynamic,4)
        for(int k=0;k<len;k++){
            int n=selected[i+k];
            items[k]=one(s,n,cutoff(n,502),target,true);
        }
        for(auto&r:items){
            Int64 a[]={r.N,r.pass,r.loss,r.vars,r.blocks,Int64(r.diag.size())};
            assert(fwrite(a,8,6,f)==6);
            if(!r.diag.empty())assert(fwrite(r.diag.data(),8,r.diag.size(),f)==r.diag.size());
            if(r.pass<0){printf("miss %d\n",r.N);fails++;}
            else if(r.loss>peak){peak=r.loss;at=r.N;}
        }
#endif
        done+=len;
        printf("chunk %d %d %d %d %d %.3f\n",selected[i],selected[j-1],len,done,fails,omp_get_wtime()-st);
        fflush(stdout);i=j;
    }
#ifdef CHECK
    assert(fgetc(f)==EOF&&!ferror(f));
#endif
    assert(fclose(f)==0);
    assert(size_t(done)==selected.size());
    printf("summary %d %d %d %d %.3f\n",done,fails,at,peak,omp_get_wtime()-st);
    return 0;
}
