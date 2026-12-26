# Exact strict-chart depth-two separation at order nine and sparse Hessian certificates

26 December 2026. The [all-chart Walsh construction](https://github.com/eliottcassidy2000/math/commit/6cc8bd62ebaf39af8f8b1ee808db50f32ed9aabb) scales to all **268,435,456** strict Hamilton chart states at order nine. The scalar H observer is exactly separating at horizon two. Every radius-one collision has an explicit rank-two minor certificate from its second-toggle differences. The result is finite, not an all-order separation theorem.

## 1. Exact entire-chart census

|quantity|n=8|n=9|
|---|---:|---:|
|free tiles|21|28|
|strict masks|2,097,152|268,435,456|
|eligible path words|16,687|148,329|
|max H|661|3,357|
|distinct H values|320|1,520|
|sum of H over chart|815,136,768|461,027,409,920|
|radius-one classes|2,096,022|268,351,991|
|radius-two classes|2,097,152|268,435,456|
|radius-one equal-signature unordered pairs|1,192|84,370|
|radius-two equal-signature unordered pairs|0|0|
|min number of distinct second-toggle values per radius-one collision|39|38|

The radius-one signatures are ordered: (H(x),H(x xor e_0),...,H(x xor e_(m-1))). Radius-two comparison only needs the unordered distinct pairs of letters, as equal consecutive toggles return to the same state.

## 2. Rank certificate on the rare collisions

For every radius-one collision x,y form the symmetric m by m integer matrix D with diagonal zero and
```
D_ij=H(x xor e_i xor e_j)-H(y xor e_i xor e_j).
```
This equals the difference of their mixed finite-difference matrices because the base and all first-toggle terms cancel. A nonzero off-diagonal entry certifies rank at least two via the corresponding principal minor det = -D_ij^2. This minor is nonzero even modulo 65521, since each H is between 1 and 3357. No floating-point rank test is involved. The exact scan found at least 38 nonzero upper-triangular entries in every one of the 84,370 order-nine collision pairs (the minimum is attained twice). Thus, **conditional on a trusted radius-one signature**, the complete radius-two bank has Hamming distance at least 38 between candidate states; it corrects up to 18 wrong second-toggle reports, or any mix e wrong and s marked erased with 2e+s<38. This does not claim robustness when the radius-one signature itself is corrupted.

For example x=85,464,817, y=87,561,907 have the same complete radius-one signature; the two-toggle mask 3 changes the reported H by 464 between them. Its principal rank-two minor is -464^2. Ten independently recomputed witness pairs verify every base/first-toggle equality and the indicated separating second-toggle read (600 separate ordinary subset-DP counts).

The minimum nonzero second difference observed across all pairs is 2. The nonzero support histogram is exact, with 34,764 pairs at support 74, 17,098 at support 83, and 6,146 each at support 66 and 71. The full histogram is produced by the replay.

## 3. Algorithm and arithmetic safety

Accumulate scaled Walsh coefficients as in the preceding note, at scale 2^(n-1). The total absolute path contribution for n=9 is bounded by 148,329*256=37,972,224 <2^31, so all signed int32 butterfly operations are exact. After the transform validate divisibility by the scale, positivity and the unique H=1 state, then store H in uint16.

Each radius-one signature is hashed into 36 bits, packed together with its actual 28-bit mask in a uint64 key. Sort the keys and compare every pair in an equal-hash block by the full ordered H values, not by hash alone. The scan visits 608,473 equal-hash unordered pairs; only 84,370 are genuine radius-one collisions. Equal full signatures must have equal hash, while a hash collision is explicitly tested and cannot hide or invent a result. Distinct classes are counted by marking a state non-first in the class if an earlier state exactly agrees. For each genuine equality compare all 378 second-toggle pairs and record a nonzero minor witness. This is a straightforward exact sparse-Hessian test rather than a full matrix rank computation over all 2^28 states.

The replay uses roughly 0.5 GiB for the H array and 2 GiB for the packed keys at n=9 (plus parallel sorting workspace). It ran in around 26 seconds on the available eight-worker CPU configuration. The time is descriptive and machine-dependent, not a complexity claim. No enumeration of ordinary isomorphism classes is needed.

## 4. Standalone C++ replay

Compile with GCC: `g++ -O3 -march=native -fopenmp chart_depth.cpp -o chart_depth`. Run `OMP_NUM_THREADS=8 ./chart_depth 8` to reproduce the smaller bank independently, then `OMP_NUM_THREADS=8 ./chart_depth 9`.

```cpp

#include <bits/stdc++.h>
#include <omp.h>
#include <parallel/algorithm>
using namespace std;
using U=uint32_t; using L=uint64_t;
int n,m; U N; int id[12][12]; vector<int32_t> a;
L words=0,scale;
void dfs(int last,U left,U used,U rev){
 if(!left){++words; int v=scale>>__builtin_popcount(used); for(U q=used;;q=(q-1)&used){a[q]+=__builtin_parity(q&rev)?-v:v;if(!q)break;}return;}
 while(left){int v=__builtin_ctz(left);left^=1u<<v;if(last>=0&&v==last-1)continue; /* iterate with original remaining set passed separately below */ }
}
void walk(int last,U left,U used,U rev){
 if(!left){++words; int v=scale>>__builtin_popcount(used);for(U q=used;;q=(q-1)&used){a[q]+=__builtin_parity(q&rev)?-v:v;if(!q)break;}return;}
 for(U z=left;z;z&=z-1){int v=__builtin_ctz(z);if(last>=0&&v==last-1)continue;U b=last<0||id[last][v]<0?0:1u<<id[last][v];walk(v,left^(1u<<v),used|b,rev|(v<last?b:0));}
}
L mix(L h){h^=h>>30;h*=0xbf58476d1ce4e5b9ULL;h^=h>>27;h*=0x94d049bb133111ebULL;h^=h>>31;return h;}
int main(int argc,char**argv){
 n=argc>1?atoi(argv[1]):9;memset(id,-1,sizeof id);for(int i=0;i<n;i++)for(int j=i+2;j<n;j++)id[i][j]=id[j][i]=m++;
 N=1u<<m;scale=1u<<(n-1);double start=omp_get_wtime();a.resize(N);walk(-1,(1u<<n)-1,0,0);cerr<<"coeff words "<<words<<" sec "<<omp_get_wtime()-start<<"\n";
 assert(words*scale<INT_MAX);
 for(int b=0;b<m;b++){U len=1u<<b;
 #pragma omp parallel for schedule(static)
 for(U t=0;t<N/2;t++){U i=((t>>b)<<(b+1))|(t&(len-1));int p=a[i],q=a[i+len];a[i]=p+q;a[i+len]=p-q;}
 if(b%7==6)cerr<<"walsh "<<b+1<<" sec "<<omp_get_wtime()-start<<"\n";
 }
 vector<uint16_t> H(N);L sum=0;int mx=0,mn=INT_MAX,one=0,bad=0;
 #pragma omp parallel for reduction(+:sum,one,bad) reduction(max:mx) reduction(min:mn)
 for(U i=0;i<N;i++){if(a[i]%scale||a[i]<0||a[i]/scale>65535)bad++;int v=a[i]/scale;H[i]=v;mx=max(mx,v);mn=min(mn,v);sum+=v;one+=v==1;}
 assert(!bad&&one==1&&mn==1&&H[0]==1);vector<int32_t>().swap(a);
 set<uint16_t> vals;vector<uint8_t> present(mx+1);for(U i=0;i<N;i++)present[H[i]]=1;int init=accumulate(present.begin(),present.end(),0);
 cerr<<"H min "<<mn<<" max "<<mx<<" sum "<<sum<<" init "<<init<<" sec "<<omp_get_wtime()-start<<"\n";
 vector<L> keys(N);L hmask=(1ULL<<(64-m))-1;
 #pragma omp parallel for schedule(static)
 for(U x=0;x<N;x++){L h=(1469598103934665603ULL^H[x])*1099511628211ULL;for(int j=0;j<m;j++)h=(h^H[x^(1u<<j)])*1099511628211ULL;h=mix(h)&hmask;keys[x]=(h<<m)|x;}
 cerr<<"hash sec "<<omp_get_wtime()-start<<"\n";
 __gnu_parallel::sort(keys.begin(),keys.end());
 cerr<<"sort sec "<<omp_get_wtime()-start<<"\n";
 L distinct1=N,distinct2=N,eqpairs=0,eq2=0,hashpairs=0;U largest=0;int minSecond=INT_MAX,minAbs=INT_MAX;vector<L> hist(m*(m-1)/2+1);vector<array<U,4>> examples;
 for(U l=0;l<N;){U r=l+1;while(r<N&&(keys[r]>>m)==(keys[l]>>m))r++;largest=max(largest,r-l);if(r-l>1)for(U i=l;i<r;i++){U x=keys[i]&(N-1);bool eq1flag=false,eq2flag=false;for(U j=l;j<i;j++){hashpairs++;U y=keys[j]&(N-1);if(H[x]!=H[y])continue;bool eq=true;for(int k=0;k<m;k++)if(H[x^(1u<<k)]!=H[y^(1u<<k)]){eq=false;break;}if(!eq)continue;
 eqpairs++;eq1flag=true;int nonzero=0,md=INT_MAX;U first=0;
 for(int k=0;k<m;k++)for(int t=k+1;t<m;t++){U d=(1u<<k)|(1u<<t);int z=int(H[x^d])-int(H[y^d]);if(z){nonzero++;md=min(md,abs(z));if(!first)first=d;}}
 hist[nonzero]++;minSecond=min(minSecond,nonzero);if(nonzero){minAbs=min(minAbs,md);if(examples.size()<10)examples.push_back({y,x,first,U(abs(int(H[x^first])-int(H[y^first])))});}else{eq2++;eq2flag=true;cerr<<"DEPTH2 COLLISION "<<x<<" "<<y<<" H "<<H[x]<<"\n";}
 }if(eq1flag)distinct1--;if(eq2flag)distinct2--;}l=r;}
 cout<<"n "<<n<<" m "<<m<<" N "<<N<<" words "<<words<<" max "<<mx<<" sum "<<sum<<" init "<<init<<" distinct1 "<<distinct1<<" distinct2 "<<distinct2<<" eqpairs "<<eqpairs<<" eq2 "<<eq2<<" hashpairs "<<hashpairs<<" largest "<<largest<<" minSecond "<<minSecond<<" minAbs "<<minAbs<<" time "<<omp_get_wtime()-start<<"\n";
 cout<<"examples";for(auto v:examples)cout<<" "<<v[0]<<","<<v[1]<<","<<v[2]<<","<<v[3];cout<<"\nhist";for(size_t i=0;i<hist.size();i++)if(hist[i])cout<<" "<<i<<":"<<hist[i];cout<<"\n";
}

```

## 5. Archive bridge and next boundary

The [strict-chart memory defect](https://github.com/eliottcassidy2000/each-problem/commit/a51cd9c7ffbedcaae9daa2eb2a30008ff7befd60) is an operator statement about projected random walks. The present D instead records equality of two named deterministic future languages; they share loss of the within-class register, not the same operator. The [March S277 projected alphabet](https://github.com/eliottcassidy2000/math/commit/333954ed0522730a2735dbbdc5d80407e1fd3ba5) never records these mixed differences. [Ordered spine fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hamilton-spine-tiling-fibers-and-recursive-state.md) supply the actual bit positions before any quotient.

Order ten would have 2^36 masks. The dense Walsh approach cannot simply allocate that array on the same machine. A structural mixed-difference separation theorem, or a sparse only-candidate construction, would be a distinct advance. Neither unrestricted Hamilton counts, Collatz, nor Gilbreath is resolved.
