# Exactly 45 six-step Rule 30 backgrounds can carry disjoint discrepancy languages

Continue [Shannon's full separation graph](https://github.com/eliottcassidy2000/math/commit/3ea595e517351d763546a3a39ebd4d106a695e4a), which gave a 42-background packing by width nine. The exact maximum at each reader width is
\[
 \begin{array}{c|c}
 \text{width }w&\text{maximum pairwise-disjoint family}\\\hline
 0\le w\le5&2^w\\
 6\le w\le8&40\\
 w\ge9&45.
 \end{array}
\]
This is for discrepancy words after six updates, not raw final-state words and not temporal return periods. In particular 45 is the exact ultimate packing size, and the last increase happens already at width nine.

## Short upper certificates

As in the separation-graph proof, keep a pair of raw suffix states and retain product transitions only when their emitted bits agree. Sink elimination assigns to a removed pair the earliest width at which the common language is empty. All remaining pairs have a common word at every width. This is exact because a length-\(w\) common word is exactly a length-\(w\) walk in that product.

At width \(w\), connect two backgrounds iff their languages are disjoint by \(w\). The packing problem is maximum clique. Equal **open** neighborhoods are nonadjacent twins and can be replaced by a single representative. At widths 8 and 16 there are respectively 1,158 and 1,259 representatives. A color-sorted exact branch search proves upper bounds 40 and 45, using only 195 and 323 recursive calls in the replay. In a search node greedily color the candidate graph. Each color class is independent, so the color count is an upper bound on the added clique size. Visiting vertices in reversed color order also makes each prefix bound valid when higher colors have been removed. Starting with the lower certificates cuts the search without any heuristic assumption. At width 16 the separation graph has already stabilized, by the same pair calculation.

The code explicitly certifies packings of sizes \(2,4,8,16,32,40,45\) at widths \(1,2,3,4,5,6,9\). The bound \(2^w\) for the first five is the size of the entire output alphabet at that width. Monotonicity and the two exact clique checks fill in every other width.

## Standalone exact replay

Compile as C++17. The arrays use fewer than 32 MB; the lower packings are provided as fixed witnesses so there is no random search in this replay.

```cpp
#include <cstdio>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <random>
#include <set>
#include <numeric>
#include <cstdlib>
using B=std::array<uint64_t,32>;
constexpr int p=6,d=11,n=1<<d,m=n-1;
std::vector<uint8_t> deg(n*n),Y(2*n);std::vector<uint16_t>D(n*n);std::vector<uint32_t>Q;
void graph(){
 for(int f=0;f<2*n;f++){int x=f;for(int t=0;t<p;t++)x^=((x<<1)|(x<<2))&8191;Y[f]=(x>>12)&1;}
 for(int u=0;u<n;u++){int a=Y[2*u]+Y[2*u+1];for(int v=0;v<n;v++){int b=Y[2*v]+Y[2*v+1],i=u*n+v;deg[i]=a*b+(2-a)*(2-b);if(!deg[i]){Q.push_back(i);D[i]=1;}}}
 for(size_t z=0;z<Q.size();z++){int i=Q[z],u=i>>d,v=i&m,up=u>>1,vp=v>>1;for(int a=0;a<2;a++)for(int b=0;b<2;b++)if(Y[u+a*n]==Y[v+b*n]){
  int j=(up+a*(n>>1))*n+(vp+b*(n>>1));D[j]=std::max(D[j],uint16_t(D[i]+1));if(--deg[j]==0)Q.push_back(j);
 }}
}
std::vector<B>A(n);
int ct(const B&a){int t=0;for(auto x:a)t+=__builtin_popcountll(x);return t;}
bool at(const B&a,int i){return (a[i>>6]>>(i&63))&1;}
void erase(B&a,int i){a[i>>6]&=~(uint64_t(1)<<(i&63));}
int first(const B&a){for(int w=0;w<32;w++)if(a[w])return 64*w+__builtin_ctzll(a[w]);return -1;}
int overlap(const B&a,const B&b){int t=0;for(int i=0;i<32;i++)t+=__builtin_popcountll(a[i]&b[i]);return t;}

#include <map>
std::vector<int> R;int N;
std::vector<B> adj;
std::vector<int> deg0,best,stack;
uint64_t calls=0,cap=1000000;
bool abort_search=false;
B mask(){ B a{};for(int i=0;i<N;i++)a[i>>6]|=uint64_t(1)<<(i&63);return a;}
void expand(B P){
 if(++calls>cap){abort_search=true;return;}
 std::vector<int> v,col;B U=P;int j,k=0;
 while(first(U)>=0){++k;B T=U;while((j=first(T))>=0){v.push_back(j);col.push_back(k);erase(U,j);erase(T,j);for(int i=0;i<32;i++)T[i]&=~adj[j][i];}}
 for(int j=int(v.size())-1;j>=0;j--){
  if(stack.size()+col[j]<=best.size())return;
  int w=v[j];B Q;for(int l=0;l<32;l++)Q[l]=P[l]&adj[w][l];
  stack.push_back(w);
  if(first(Q)<0){if(stack.size()>best.size())best=stack;}
  else expand(Q);
  stack.pop_back();if(abort_search)return;erase(P,w);
 }
}
const std::vector<std::vector<int>> witnesses={{1,2},{1,2,4,7},{2,4,7,8,16,26,37,58},{2,4,7,8,13,17,21,26,29,37,53,58,69,106,121,138},{2,5,11,17,21,29,45,53,74,101,107,121,123,125,133,143,189,205,245,249,267,285,298,301,309,330,357,373,413,445,541,861},{21,29,42,53,85,101,107,121,139,143,170,205,213,229,249,267,283,309,341,346,357,413,426,469,485,533,554,661,682,725,741,853,938,997,1237,1281,1509,1722,1765,1978},{77,85,101,103,107,138,157,205,213,229,266,305,341,357,363,411,413,426,469,485,491,554,597,619,650,661,669,680,725,741,875,889,911,925,938,997,1114,1195,1237,1290,1493,1509,1765,1890,2005}};

bool separate(int i,int j,int w){int s=i*n+j;return i!=j&&!deg[s]&&D[s]<=w;}
void upper(int W,int known){
 R.clear();adj.clear();best.clear();stack.clear();calls=0;abort_search=false;
 for(auto &b:A)b.fill(0);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(separate(i,j,W))A[i][j>>6]|=uint64_t(1)<<(j&63);
 std::map<B,int> reps;for(int i=0;i<n;i++)reps.emplace(A[i],i);
 for(auto [a,i]:reps)R.push_back(i);
 std::sort(R.begin(),R.end(),[](int v,int w){return ct(A[v])>ct(A[w]);});
 N=R.size();adj.resize(N);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(at(A[R[i]],R[j]))adj[i][j>>6]|=uint64_t(1)<<(j&63);
 best.resize(known);
 expand(mask());if(abort_search||best.size()!=size_t(known))abort();
 printf("width %d: exact upper %d, %d representatives, %llu branch calls\n",W,known,N,(unsigned long long)calls);
}
int main(){
 graph();const int W[]={1,2,3,4,5,6,9};
 for(int k=0;k<7;k++)for(int i:witnesses[k])for(int j:witnesses[k])if(i!=j&&!separate(i,j,W[k]))abort();
 int max=0;for(int i=0;i<n*n;i++)if(!deg[i])max=std::max(max,int(D[i]));if(max!=16)abort();
 upper(8,40);upper(16,45);
}

```
