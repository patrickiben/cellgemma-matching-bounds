// Independent full-stream parser. libc conversion, per-cell top-k checks, independent grouping.
#include <zlib.h>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <cmath>
#include <algorithm>
using namespace std;
void ok(bool v){if(!v)exit(3);}
int main(int argc,char**argv){
    ok(argc==3);
    ifstream side(argv[1]); int n;side>>n;vector<int> mito(23537);for(auto&j:mito)side>>j;
    vector<unsigned> sums(n*23537), features(23537);
    vector<float> fp(23537);vector<unsigned> qc;char line[256];auto in=gzdopen(0,"rb");gzbuffer(in,1<<20);
    for(int i=0;i<3;i++)ok(gzgets(in,line,sizeof line)!=nullptr);
    vector<int> hist(1000000);
    int last=0,group=0,total=0,count=0,m=0,hi=0;
    auto flush=[&](){
      qc.push_back(total);qc.push_back(count);qc.push_back(m);
      int left=0,top=0,x=hi;
      for(int k:{50,100,200,500}){
        while(left<k&&x>0){
          int inc=min(hist[x],k-left);top+=x*inc;left+=inc;hist[x]-=inc;
          if(hist[x]==0)--x;
        }
        qc.push_back(top);
      }
      fill(hist.begin(),hist.begin()+hi+1,0);hi=count=m=total=0;
    };
    unsigned long long cnt=0;
    while(gzgets(in,line,sizeof line)){
      char*p;long r=strtol(line,&p,10),j=strtol(p,&p,10)-1;
      double v=strtod(p,&p);ok(*p=='\n'&&r>=1&&r<=713403&&j>=0&&j<23537&&v>0&&v<hist.size()&&v==int(v));
      if(r!=last){
        ok(last+1==r);if(last)flush();last=r;
        ok(bool(side>>group)&&group>=0&&group<n);
      }
      int a=int(v);sums[group*23537+j]+=a;features[j]++;fp[j]+=float(a);total+=a;count++;m+=mito[j]*a;
      hi=max(hi,a);hist[a]++;++cnt;
    }
    flush();ok(cnt==1466970838ULL&&last==713403&&gzeof(in)&&gzclose(in)==Z_OK);
    FILE*f=fopen(argv[2],"wbx");ok(f!=nullptr);
    for(auto &v:{&sums,&features,&qc})ok(fwrite(v->data(),sizeof(unsigned),v->size(),f)==v->size());
    ok(fwrite(fp.data(),sizeof(float),fp.size(),f)==fp.size());ok(fclose(f)==0);
}
