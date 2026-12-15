# The 128-cell own-cap prime-deletion threshold is 41 versus 40

**Finite exact.** The source windows start at the first 20,000 odd primes. For q=128 and deletion budget k take 256+k consecutive original labels, delete exactly k, and test constant parity across q cells at depth 127 of the retained half-gap row. Test each target parity independently; cap means the original window's largest full prime gap. The kept primes need not remain consecutive. This does not bound the unedited Gilbreath wall.

| Target parity | Deletions | Uncapped starts | Own-cap starts | (source, repair) pairs |
|---|---:|---:|---:|---:|
| 0 | 38 | 0 | 0 | 0 |
| 0 | 39 | 4 | 0 | 0 |
| 0 | 40 | 9 | 0 | 0 |
| 0 | 41 | 21 | 1 | 8,443,209,600 |
| 1 | 39 | 0 | 0 | 0 |
| 1 | 40 | 2 | 2 | 28,366,848,000 |

The true sampled minimum for parity zero thus rises by **two deletions**, from 39 uncapped to 41 at its original cap; at q=64 the [rise was one](gilbreath_prime_deletion_tradeoff_with_original_gap_cap_20261215.md). Parity one stays at 40. At these own-cap minima every retained tape pins both original endpoints. Uncapped feasibility is monotone in k at a fixed start: append a source label and delete it. Hence checking 38 and 39 respectively excludes every smaller budget as well.

The parity-zero start is **4,297**, original cap **32**. Parity-one starts **57,221** and **57,223** have cap **58** and **14,183,424,000** repairs each. These two windows contain the **same** 14,183,424,000 sets of absolute deletions: the first window's second label 57,223 is kept in every repair (checked by the [independent second-label rectangle counter](gilbreath_capped_deletion_box_decoder_and_slide_20261215.md)). Sliding drops 57,221 and adds 60,493 of the same sign, after the retained endpoint 60,457, a new gap of 36≤58. This is an injection preserving absolute deletions, and the observed equal exact counts make it a bijection. The two repair counts count source/repair pairs, not twice as many choices of deleted prime labels.

## Independent checks and archive connection

The capped computation uses the constant-lag frontier only to screen windows. The positive witness counts use the physical predecessor rectangle, explicitly check the left-to-right seam at the end, and run separate paired counters with and without the original endpoints fixed. A one-bit reachability recurrence was used as a preliminary screen before GMP counts; its decision does not replace those exact counts. The native code reproduces all q=64 own-cap totals. The uncapped census at the six q=128 budgets was independently reproduced by the ordinary bit-parallel LCS difference-row recurrence on **every cut at every start**, without using the fixed-lag jump oracle. This follows the archive's [marked graceful/square-sum exchange](../05-knowledge/results/graceful_square_exchange_20261019.md): preserve the endpoint of the actual move instead of identifying witnesses with equal summary counts.

## Replay

Compile the first block with `g++ -O3 -std=c++17 cap.cpp -lgmpxx -lgmp -o cap`. Run `./cap 64 18 13` for the previous controls, and `./cap 128 58 28` for this result. The last argument is a known lower exclusion for the uncapped search, independently checked above the stated minima by the second block. The prime sieve bound is 310,000.

```cpp
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std; using Z=mpz_class;
const int L=20000;
vector<int> p;
vector<vector<int>> R;
int q,K,c;
void build(){ R.assign(K+1,vector<int>(p.size()+1)); for(int e=0;e<=K;++e)for(int i=(int)p.size()-q-e-1;i>=0;--i) if(((p[i]^p[i+q+e])>>1&1)==c)R[e][i]=R[e][i+1]+1; }
bool pass(int i,int k){int prev[200],cur[200]; for(int j=0;j<=k;++j){
 for(int a=0;a<=j;++a){
 for(int b=0;b<=k-j;++b){int n=0;if(a)n=prev[b];if(b)n=max(n,cur[b-1]);int z=n+R[j+b-a][i+a+n];if(z>=q)return true;cur[b]=z;}
 copy(cur,cur+k-j+1,prev);
 }}return false;}
vector<int> hits(int k,bool one=false){vector<int> v;for(int i=0;i<L;++i)if(pass(i,k)){v.push_back(i);if(one)break;}return v;}
template<class I, bool boolean> pair<I,I> count(const vector<int>& A,int cap){int N=A.size();vector<int> ell(N);for(int i=0,j=0;i<N;++i){while(A[i]-A[j]>cap)++j;ell[i]=j;}I tot=0,pin=0;
 for(int s=q;s<=N-q;++s){int nx=s-q+1,ny=N-s-q+1,w=ny+1,n=(nx+1)*w;vector<I>P(n),Q(n),F(n),G(n);
 for(int a=0;a<nx;++a)if(((A[a]^A[s])>>1&1)==c){P[(a+1)*w+1]=1;if(a==0)Q[w+1]=1;}
 for(int h=1;h<q;++h){F=P;G=Q;
 for(int a=1;a<=nx;++a)for(int b=1;b<=ny;++b){int t=a*w+b;F[t]+=F[t-1]+F[t-w]-F[t-w-1];G[t]+=G[t-1]+G[t-w]-G[t-w-1];}
 fill(P.begin(),P.end(),I(0));fill(Q.begin(),Q.end(),I(0));bool some=false;
 for(int a=0;a<nx;++a)for(int b=0;b<ny;++b){int x=a+h,y=s+b+h;if(((A[x]^A[y])>>1&1)!=c)continue;
 int la=max(0,ell[x]-h+1),lb=max(0,ell[y]-s-h+1);if(la>a||lb>b)continue;int t=(a+1)*w+b+1;
 P[t]=F[t]-F[la*w+b+1]-F[(a+1)*w+lb]+F[la*w+lb];Q[t]=G[t]-G[la*w+b+1]-G[(a+1)*w+lb]+G[la*w+lb];
 if constexpr(boolean){P[t]=P[t]!=0;Q[t]=Q[t]!=0;}
 some=some||P[t]!=0;
 }if(!some)break;
 }
 for(int a=0;a<nx;++a)if(A[s]-A[a+q-1]<=cap){for(int b=0;b<ny;++b)tot+=P[(a+1)*w+b+1];pin+=Q[(a+1)*w+ny];}
 }return {tot,pin};}
int main(int argc,char** argv){q=atoi(argv[1]);K=atoi(argv[2]);int minbound=atoi(argv[3]);vector<bool>x(310001);
 for(int i=2;i<=310000;++i)if(!x[i]){if(i>2)p.push_back(i);for(long long j=1LL*i*i;j<=310000;j+=i)x[j]=1;}
 for(c=0;c<2;++c){build();int lo=minbound,hi=K;if(hits(hi,true).empty()){cout<<c<<" none "<<hi<<endl;continue;}
 while(hi-lo>1){int mid=(hi+lo)/2;if(hits(mid,true).empty())lo=mid;else hi=mid;}
 cout<<"unconstrained "<<q<<" "<<c<<" "<<hi<<endl;
 for(int k=hi;k<=K&&k<=hi+5;++k){auto v=hits(k); Z total=0,pinned=0;int cnt=0;
 for(int a:v){vector<int>A(p.begin()+a,p.begin()+a+2*q+k);int B=0;for(int i=1;i<(int)A.size();++i)B=max(B,A[i]-A[i-1]);auto flag=count<int,true>(A,B);if(!flag.first)continue;
 auto [u,w]=count<Z,false>(A,B);if(u==0||(w!=0)!=(flag.second!=0))abort();++cnt;total+=u;pinned+=w;cout<<"hit "<<q<<" "<<c<<" "<<k<<" "<<A[0]<<" "<<B<<" "<<u<<" "<<w<<endl;}
 cout<<"summary "<<q<<" "<<c<<" "<<k<<" "<<v.size()<<" "<<cnt<<" "<<total<<" "<<pinned<<endl;if(cnt)break;
 }
 }}

```

Independent uncapped replay; compile with `g++ -O3 -std=c++17 lcs.cpp -o lcs`. Its three words suffice because the longer half here has at most 169 source addresses.

```cpp
#include <bits/stdc++.h>
using namespace std;
int main(){vector<int> p;vector<bool>P(310001);for(int i=2;i<=310000;++i)if(!P[i]){if(i>2)p.push_back(i);for(long long j=1LL*i*i;j<=310000;j+=i)P[j]=1;}
 const int q=128;
 for(auto [c,k]:vector<pair<int,int>>{{0,38},{0,39},{0,40},{0,41},{1,39},{1,40}}){
 int n=0;vector<int> start;
 for(int a=0;a<20000;++a)for(int d=0;d<=k;++d){
  int l=q+d,r=q+k-d;unsigned long long m[2][3]={{0}},z[3]={0,0,0};
  for(int j=0;j<r;++j)m[(p[a+l+j]>>1&1)^c][j/64]|=1ULL<<(j%64);
  for(int i=0;i<l;++i){const auto & mm=m[p[a+i]>>1&1];unsigned long long carry=1,borrow=0;
   for(int j=0;j<3;++j){unsigned long long x=z[j]|mm[j],y=(z[j]<<1)|carry;carry=z[j]>>63;unsigned long long h=x-y-borrow;borrow=(x<y)||(borrow&&x==y);z[j]=x&~h;}}
  if(__builtin_popcountll(z[0])+__builtin_popcountll(z[1])+__builtin_popcountll(z[2])>=q){++n;start.push_back(p[a]);break;}
 }
 cout<<c<<" "<<k<<" "<<n<<":";for(int x:start)cout<<" "<<x;cout<<endl;
 }}

```
