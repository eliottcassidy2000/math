#include <immintrin.h>
#include <omp.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
constexpr int W=144,T=59, C=32;
using Edge=array<unsigned char,W>;
using VV=__m256i;
struct E {int j,v;};
int main(int argc,char**argv) {
 int stop=argc>1?atoi(argv[1]):51; int kedit=argc>2?atoi(argv[2]):3; assert(stop>=1&&stop<=T&&(kedit==3||kedit==4));
 int maxn=1967000;vector<unsigned char>s(maxn+1);
 vector<int>p;for(int j=2;j<=maxn;j++)if(!s[j]){
  if(j>2)p.push_back(j);
  if(1LL*j*j<=maxn)for(int l=j*j;l<=maxn;l+=j)s[l]=1;
 }
 int idx=find(p.begin(),p.end(),1965289)-p.begin();assert(idx+T<int(p.size()));
 Edge old{},tmp{};
 for(int i=1;i<=idx;i++){tmp[0]=(p[i]-p[i-1])/2;for(int j=1;j<min(W,i);j++)tmp[j]=abs(int(tmp[j-1])-old[j-1]);old=tmp;}
 int L[64];fill(L,L+64,-1);for(int j=0;j<W;j++)for(int h=2;h<=old[j];h++)L[h]=j;
 assert(L[2]==77&&L[20]==15&&L[21]==-1);
 vector<E> V;for(int j=0;j<=77;j++)for(int h=old[j]&1;h<=20;h+=2){
  bool valid=h!=old[j];for(int k=2;k<64;k++)if((j==L[k]&&h<k)||(j>L[k]&&h>=k))valid=false;
  if(valid)V.push_back({j,h});
 }
 assert(V.size()==353);bool pin=argc>3&&atoi(argv[3]);if(pin)V.erase(remove_if(V.begin(),V.end(),[](auto x){return x.j==13;}),V.end());const int nv=V.size();
 array<Edge,T+1> R;R[0]=old;int gap[T+1]{};
 for(int t=1;t<=T;t++){R[t][0]=gap[t]=(p[idx+t]-p[idx+t-1])/2;assert(gap[t]<64);
  for(int j=1;j<W;j++)R[t][j]=abs(int(R[t][j-1])-R[t-1][j-1]);}
 long long total=0, survive=0; bool certifiedTail=true; int maxDiff=-1;array<E,4> witness{};
 #pragma omp parallel for schedule(dynamic,1) reduction(+:total,survive) reduction(&:certifiedTail) reduction(max:maxDiff)
 for(int i=0;i<nv;i++){
  alignas(32) VV A[W],B[W]; alignas(32) unsigned char g[C],xs[C]; int first=pin?min(V[i].j,13):V[i].j;
  auto batch=[&](int j,int h, int count,int* js) {
   VV *a=A,*b=B;for(int z=first;z<W;z++)a[z]=_mm256_set1_epi8(old[z]);
   if(pin)a[13]=_mm256_set1_epi8(0); a[V[i].j]=_mm256_set1_epi8(V[i].v);a[V[j].j]=_mm256_set1_epi8(V[j].v);if(h>=0)a[V[h].j]=_mm256_set1_epi8(V[h].v);
   for(int l=0;l<count;l++) {
    int z=V[js[l]].j;_mm256_store_si256((VV*)g,a[z]);g[l]=V[js[l]].v;a[z]=_mm256_load_si256((VV*)g);
   }
   total+=count;unsigned mask=count==32?0xffffffffu:(1u<<count)-1u;
   for(int t=1;t<=stop;t++){
    int lo=first+t;VV car=_mm256_set1_epi8(R[t][lo-1]), differs=_mm256_setzero_si256();
    for(int z=lo;z<W;z++){car=_mm256_abs_epi8(_mm256_sub_epi8(car,a[z-1]));b[z]=car;differs=_mm256_or_si256(differs,_mm256_xor_si256(car,_mm256_set1_epi8(R[t][z])));}
    if((_mm256_movemask_epi8(_mm256_cmpgt_epi8(car,_mm256_set1_epi8(1)))&mask)|| R[t][W-1]>1)certifiedTail=false;
    unsigned live=~_mm256_movemask_epi8(_mm256_cmpeq_epi8(differs,_mm256_setzero_si256()))&mask;
    if(!live)return;
    if(t==stop){survive+=__builtin_popcount(live);int l=__builtin_ctz(live);
      for(int z=lo;z<W;z++){_mm256_store_si256((VV*)xs,b[z]);if(xs[l]!=R[t][z]){maxDiff=max(maxDiff,z);break;}}
      #pragma omp critical
      { witness={V[i],V[j],h>=0?V[h]:E{-1,-1},V[js[l]]};}
    }
    swap(a,b);
   }
  };
  for(int j=i+1;j<nv;j++)if(V[j].j>first){
   if(kedit==3) {
    int n=0,js[C];for(int l=j+1;l<nv;l++)if(V[l].j>V[j].j){js[n++]=l;if(n==C){batch(j,-1,n,js);n=0;}}if(n)batch(j,-1,n,js);
   } else for(int h=j+1;h<nv;h++)if(V[h].j>V[j].j){
    int n=0,js[C];for(int l=h+1;l<nv;l++)if(V[l].j>V[h].j){js[n++]=l;if(n==C){batch(j,h,n,js);n=0;}}if(n)batch(j,h,n,js);
   }
  }
 }
 printf("edits %d append %d total %lld survive %lld tail %d maxfirstdiff %d witness",kedit,stop,total,survive,certifiedTail,maxDiff);
 for(auto z:witness)printf(" (%d,%d)",z.j,z.v);puts("");
}
