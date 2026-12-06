// Fixed-k min-conflict tabu search for an independent set of size k in the conflict graph of a word pool.
// Usage: ktabu pool Kmax init k seed seconds outprefix
// Pool: lines "HEX k ..." (k<=Kmax kept). Edge iff overlap>=10. Init: hex words (subset of pool) extended greedily/randomly to k.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef unsigned long long u64; static u64 rs; static inline u64 rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int n; uint32_t *w; long *off; int *adj; int *tau,*inS,*S,*spos,sz; long long *tabu; 
// buckets for non-S vertices by tau
#define MB 64
int *bl[MB],bsz[MB],*bpos; int bcap;
void bput(int v){int t=tau[v]<MB-1?tau[v]:MB-1; bpos[v]=bsz[t]; bl[t][bsz[t]++]=v;}
void bdel(int v){int t=tau[v]<MB-1?tau[v]:MB-1; int p=bpos[v]; int l=bl[t][--bsz[t]]; bl[t][p]=l; bpos[l]=p;}
long long conf=0;
void add(int v){ bdel(v); inS[v]=1; spos[v]=sz; S[sz++]=v; conf+=tau[v];
  for(long i=off[v];i<off[v+1];i++){int u=adj[i]; if(!inS[u]) bdel(u); tau[u]++; if(!inS[u]) bput(u);} }
void rem(int v){ inS[v]=0; int p=spos[v],l=S[--sz]; S[p]=l; spos[l]=p; conf-=tau[v];
  for(long i=off[v];i<off[v+1];i++){int u=adj[i]; if(!inS[u]) bdel(u); tau[u]--; if(!inS[u]) bput(u);} bput(v); }
int main(int argc,char**argv){
  int K=atoi(argv[2]); int k=atoi(argv[4]); rs=strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL+7; double secs=atof(argv[6]);
  FILE*f=fopen(argv[1],"r"); char *buf=malloc(1<<16); int cap=1<<22; w=malloc(cap*4); n=0;
  while(fgets(buf,1<<16,f)){unsigned x;int kk; if(sscanf(buf,"%x %d",&x,&kk)==2 && kk<=K) w[n++]=x;} fclose(f);
  int *deg=calloc(n,sizeof(int));
  #pragma omp parallel for schedule(dynamic,64)
  for(int i=0;i<n;i++){int c=0; for(int j=0;j<n;j++) if(j!=i && __builtin_popcount(w[i]&w[j])>=10) c++; deg[i]=c;}
  off=malloc((n+1)*sizeof(long)); off[0]=0; for(int i=0;i<n;i++) off[i+1]=off[i]+deg[i];
  adj=malloc((size_t)off[n]*sizeof(int));
  #pragma omp parallel for schedule(dynamic,64)
  for(int i=0;i<n;i++){long p=off[i]; for(int j=0;j<n;j++) if(j!=i && __builtin_popcount(w[i]&w[j])>=10) adj[p++]=j;}
  fprintf(stderr,"pool n=%d edges=%ld\n",n,off[n]/2);
  tau=calloc(n,4); inS=calloc(n,4); S=malloc(n*4); spos=malloc(n*4); tabu=calloc(n,8); bpos=malloc(n*4);
  for(int t=0;t<MB;t++){bl[t]=malloc(n*4);bsz[t]=0;} for(int i=0;i<n;i++) bput(i);
  FILE*g=fopen(argv[3],"r"); while(fgets(buf,1<<16,g)){ if(buf[0]=='$'||buf[0]=='#') continue; unsigned x; if(sscanf(buf,"%x",&x)!=1) continue;
    for(int i=0;i<n;i++) if(w[i]==x){ if(!inS[i]) add(i); break;} } fclose(g);
  fprintf(stderr,"init %d conf %lld\n",sz,conf);
  while(sz>k){ int u=S[rnd()%sz]; rem(u);} 
  while(sz<k){ int t=0; while(bsz[t]==0) t++; add(bl[t][rnd()%bsz[t]]); }
  fprintf(stderr,"start k=%d conf=%lld\n",sz,conf);
  long long best=conf; clock_t t0=clock(); long long it=0; int *cand=malloc(n*4);
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){ it++;
    if(conf==0){ char fn[512]; sprintf(fn,"%s_k%d.txt",argv[7],sz); FILE*o=fopen(fn,"w"); for(int i=0;i<sz;i++) fprintf(o,"%08X\n",w[S[i]]); fclose(o);
       fprintf(stderr,"it=%lld t=%.1fs FOUND k=%d\n",it,(double)(clock()-t0)/CLOCKS_PER_SEC,sz); k++; best=1<<30;
       int t=0; while(bsz[t]==0) t++; add(bl[t][rnd()%bsz[t]]); continue; }
    // pick u: random conflicting non-tabu S vertex, prefer max tau among 3 samples
    int c=0; for(int i=0;i<sz;i++){int x=S[i]; if(tau[x]>0 && tabu[x]<=it) cand[c++]=x;}
    if(c==0){ for(int i=0;i<sz;i++){int x=S[i]; if(tau[x]>0) cand[c++]=x;} }
    int u=cand[rnd()%c]; for(int r=0;r<2;r++){int y=cand[rnd()%c]; if(tau[y]>tau[u]) u=y;}
    rem(u); tabu[u]=it+10+rnd()%10;
    // pick v not in S non-tabu, min tau (aspiration if leads to new best)
    int v=-1; for(int t=0;t<MB && v<0;t++){ if(bsz[t]==0) continue; 
        for(int tries=0;tries<50;tries++){ int y=bl[t][rnd()%bsz[t]]; if(y!=u && (tabu[y]<=it || conf+t<best)) {v=y;break;} }
        if(v<0 && bsz[t]>0){ for(int q=0;q<bsz[t];q++){int y=bl[t][q]; if(y!=u && tabu[y]<=it){v=y;break;}} } }
    if(v<0) v=u;
    add(v); tabu[v]=it+ (int)(0.6*conf) + rnd()%10;
    if(conf<best){best=conf; fprintf(stderr,"it=%lld t=%.1fs k=%d conf=%lld\n",it,(double)(clock()-t0)/CLOCKS_PER_SEC,sz,conf);}
    if(it%500000==0) fprintf(stderr,"it=%lld k=%d conf=%lld best=%lld\n",it,sz,conf,best);
  }
  printf("pool=%d K=%d seed=%s iters=%lld final_k=%d best_conf_at_k=%lld\n",n,K,argv[5],it,sz,best);
  return 0;}
