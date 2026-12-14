// Single-pass reader for the exact integer MatrixMarket text used in the Sanger release.
// argv[1] is one group id per cell. Output group sums, row sums/nnz and gene nnz.
#include <zlib.h>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <algorithm>
using namespace std;
void require(bool ok, const char* why) {if (!ok){cerr<<why<<"\n";exit(2);}}
static inline unsigned number(const char*&p,const char delimiter){
    unsigned n=0; const char *s=p;
    while (*p>='0'&&*p<='9'){n=n*10+(*p++)-'0';}
    require(p-s>0 && p-s<9 && *p++==delimiter,"invalid number");
    return n;
}
template<typename T>void put(FILE *f,const vector<T>&v){
    require(fwrite(v.data(),sizeof(T),v.size(),f)==v.size(),"binary write");
}
int main(int argc,char**argv){
  require(argc==3,"args");
  constexpr unsigned N=713403, G=23537;
  ifstream map(argv[1]);vector<uint32_t> id(N);unsigned K=0;
  for(auto &v:id){require(bool(map>>v)&&v<1000,"group");K=max(K,v+1);}
  vector<uint64_t> total(K*G),row(N);
  vector<uint32_t> col_n(G),row_n(N);
  auto gz=gzdopen(0,"rb");require(gz!=nullptr,"gz");gzbuffer(gz,1024*1024);
  char line[256];
  for(auto s:{"%%MatrixMarket matrix coordinate real general\n","%\n","713403 23537 1466970838\n"})
    require(gzgets(gz,line,sizeof(line)) && !strcmp(line,s),"unexpected MatrixMarket header");
  unsigned prev=0,pc=0;uint64_t nonzero=0;
  static char buf[(1<<22)+128];int rem=0;
  while(true){
    int bytes=gzread(gz,buf+rem,1<<22);require(bytes>=0,"gzip crc/read error");if(!bytes)break;
    const char*p=buf,*end=buf+bytes+rem,*stop=end;while(stop>buf && stop[-1]!='\n')--stop;
    require(end-stop<80,"bad line length");
    while(p<stop){
      unsigned r=number(p,' '), c=number(p,' ');
      require(r>0&&r<=N&&c>0&&c<=G&&(r>prev||(r==prev&&c>pc)),"matrix order");
      prev=r;pc=c;
      unsigned a=number(p,'.');const char*b=p;
      unsigned frac=number(p,'e');require(p-b==8&&a>=1&&a<=9&&*p++=='+',"mantissa");
      unsigned expo=number(p,'\n'); require(expo<=7,"exponent");
      constexpr unsigned div[]={10000000,1000000,100000,10000,1000,100,10,1};
      unsigned mant=a*10000000+frac;
      require(mant%div[expo]==0,"non-integer");
      unsigned n=mant/div[expo];
      total[id[r-1]*G+(c-1)]+=n;row[r-1]+=n;++col_n[c-1];++row_n[r-1];++nonzero;
    }
    require(p==stop,"row framing");rem=end-stop;memmove(buf,stop,rem);
  }
  require(rem==0&&nonzero==1466970838ULL&&prev==N&&gzeof(gz)&&gzclose(gz)==Z_OK,"premature end");
  FILE* f=fopen(argv[2],"wbx");require(f,"exclusive output");
  put(f,total);put(f,row);put(f,row_n);put(f,col_n);require(fclose(f)==0,"close");
  cerr<<"rows "<<N<<" nonzero "<<nonzero<<" columns "<<G<<" groups "<<K<<"\n";
}
