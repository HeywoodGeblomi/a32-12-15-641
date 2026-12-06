// Exhaustive scan of all 15-subsets of [32]; count conflicts (overlap>=10) with a code.
// Output: histogram of conflict counts (capped at KMAX+1) and list of words with <=KOUT conflicts.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
#define KMAX 8
uint32_t code[4096]; int M;
static inline uint32_t nextc(uint32_t v){uint32_t t=v|(v-1);return (t+1)|(((~t&-~t)-1)>>(__builtin_ctz(v)+1));}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int KOUT=atoi(argv[2]); FILE*out=fopen(argv[3],"w");
  char buf[256]; M=0;
  while(fgets(buf,256,f)){ if(buf[0]=='$'||buf[0]=='#'||strlen(buf)<8) continue; code[M++]=strtoul(buf,0,16);}
  fclose(f); fprintf(stderr,"loaded %d\n",M);
  // chunks: top 3 bits a>b>c, remaining 12-subset of [0,c)
  int ch[5000][3]; int nch=0;
  for(int a=31;a>=2;a--)for(int b=a-1;b>=1;b--)for(int c=b-1;c>=0;c--) if(c>=12){ch[nch][0]=a;ch[nch][1]=b;ch[nch][2]=c;nch++;}
  long long hist[KMAX+2]; memset(hist,0,sizeof hist); long long total=0;
  #pragma omp parallel
  { long long h[KMAX+2]; memset(h,0,sizeof h); long long tt=0;
    #pragma omp for schedule(dynamic,1)
    for(int i=0;i<nch;i++){
      uint32_t top=(1u<<ch[i][0])|(1u<<ch[i][1])|(1u<<ch[i][2]); int c=ch[i][2];
      uint32_t lim = (c==32)?0:(1u<<c);
      uint32_t s=(1u<<12)-1;
      while(s<lim){
        uint32_t x=top|s; int k=0;
        for(int j=0;j<M;j++){ if(__builtin_popcount(x&code[j])>=10){ if(++k>KMAX) break; } }
        h[k]++; tt++;
        if(k<=KOUT){
          #pragma omp critical
          { fprintf(out,"%08X %d",x,k);
            for(int j=0;j<M;j++) if(__builtin_popcount(x&code[j])>=10) fprintf(out," %d",j);
            fprintf(out,"\n"); }
        }
        s=nextc(s);
      }
    }
    #pragma omp critical
    { for(int k=0;k<KMAX+2;k++) hist[k]+=h[k]; total+=tt; }
  }
  printf("total=%lld\n",total);
  for(int k=0;k<=KMAX;k++) printf("conflicts=%d count=%lld\n",k,hist[k]);
  printf("conflicts>%d count=%lld\n",KMAX,hist[KMAX+1]);
  fclose(out); return 0;
}
