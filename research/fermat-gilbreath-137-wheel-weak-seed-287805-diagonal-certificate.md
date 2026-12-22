# Gilbreath: one additional wheel prime, weak binary seed, and the 287805 diagonal

**Exact finite result in the indexed wheel relaxation, not an infinite prime-gap proof.** Add the divisibility test at 137 to the previous cutoff-131 bank. Instead of requiring a fixed exact earliest-completion prefix, require only its **leading wall through row 120 and binary row 120**. With the actual indexed mod-4 tape through prime 16,290,089 (N=2^20 positive half-gaps from 3), and all earlier/future raw half-gaps bounded by this wheel's sharp indexed bounds, every allowed suffix of up to **212,806** gaps from rank 75,000 has binary half-gap apices. Thus the certified absolute rank diagonal ends at **287,805**, with first inconclusive upper 2 at 287,806. The same proof covers all later possible splice ranks through that diagonal: 22,643,303,221 rank-length pairs, not independent computations. On the previous 64 selected ranks, this gives a common length **52,282**, against 704 in the prior fixed-reference cutoff-131 computation. A cap at 139 extends the corresponding weak-seed diagonal to 292,391, but the second extra prime gives a much smaller improvement than the first.

This extends [Euclid's 704-gap selected-splice two-step bound](https://github.com/eliottcassidy2000/math/blob/39d0540ebfc8672cfdd7e9747c0b921dbb55ad05/research/euclid-gilbreath-131-wheel-two-step-correlation-704-gap-splice.md) and differs from his and [Hardy's local exact multi-box hulls](https://github.com/eliottcassidy2000/math/blob/fd33ee43a8f2b1f41ca700d8d01a8de654248de8/research/hardy-gilbreath-fixed-depth-exact-box-image-and-sharp-gap.md). We first tested exact localized third-row extrema and small compatible two-site relations on the cutoff-131 bottleneck, but the first failure at 705 persisted. The decisive new information is the next arithmetic rail, not those local refinements.

## 1. Indexed raw aperture and the seed

Let p_0,...,p_N be the odd primes starting at 3. The data used for the weak certificate are the bit tape p_i mod 4, its first and last prime, and the finite sieve cutoff c. List all odd integers in [3,p_N] not divisible by any prime <=c, retaining the small primes themselves. Let E_i and L_i be the earliest and latest compatible positions in that list (same named modulo-four bits, strict increasing order, fixed endpoints). The greedy scans are extremal: induct from either end, picking the first/last legal address. Every legal completion x belongs to E_i<=x_i<=L_i in actual integer coordinates. Therefore half-gap a_i=(x_i-x_{i-1})/2 lies in the parity interval with minimum 1 or 2 as appropriate, and upper

    H_i=(L_i-E_(i-1))/2.

The individual upper is sharp for the relaxed wheel: graft the earliest completion through i-1 to the latest completion from i onwards; strict compatibility follows from existence of an actual completion. These maxima need not be simultaneously attainable, so the independent interval relaxation is conservative.

For a splice starting at i, suppose the preceding prefix of i-1 half-gaps has the same indexed parities and respects H_j. Only require that its leading half-gap apices are binary up through depth119 and that its entire row120 is binary. We do NOT supply their actual magnitudes, a fixed earliest path, or the first 120 right-boundary driver values. The row120 condition is a seed input, not derived from the indexed mod-4 bits alone. Once that row is binary, every later row inside the old prefix is binary.

The actual prime prefix for i=75000 ends at 951193, maximum half-gap57; direct integer sieve verification checks row120 binary and the leading wall through it. The earliest-reference prefix also passes, cap60. Both checks are independent of the proof that accepts ANY prefix meeting the seed assumptions. One can verify the actual prefix by a sieve bounded by its own square root; this is not a claim that the weak seed is already forced by cutoff137. The finite true-prime wall itself was previously computationally verified much farther; the advance is robustness over relaxed suffix completions.

## 2. Upper-only parity transport

Write X_(r,j) for row r of the half-gap triangle in appended-column indexing, j=0,...,m-1. The right-edge old-prefix driver at row r has parity z_r, read by Pascal/XOR from the reversed known half-gap parity prefix. Its upper for r<120 is simply B=max_{1<=a<i} H_a, adjusted down by at most one to parity z_r. This is valid because |x-y|<=max(x,y) for nonnegative inputs. For r>=120 the driver is exactly z_r while it remains inside the old prefix. It is immaterial what any of the first 120 actual driver values were.

Every bound U is chosen of the correct parity, so the lower bound U mod 2 is encoded by its own lowest bit. For two boxes with upper U,V of known parity, their absolute difference is bounded by

    max(U-(V mod 2), V-(U mod 2)).

For interior appended columns retain the previous row as well, intersecting with the two-step bound

    ||x-y|-|y-z|| <= |x-z|.

In the new representation the two extrema use exactly the same upper-only max formula, with inputs two columns apart in the row two steps back. Taking their minimum preserves parity and validity. This is WEAKER than using exact lower bounds, but is sufficient here and much faster in a vectorized native implementation. At a first/last-column boundary omit the extra two-step cut, so no extrapolation beyond the triangle occurs.

When r=i-1+j the cell X_(r,j) is the half-gap apex of the length-(i+j) tape. Check it before dropping that column. If the active appended row is binary at some r>=120, all future active rows remain binary by the old binary driver and the absolute-difference update. The leading original prime-2 wall then remains one because its next value is |1-2A| with A a binary half-gap apex. No assumption on later unused gaps is made: the apex depends only on the appropriate raw prefix.

## 3. A single diagonal covers a whole triangle of splices

If a proof holds for an earlier splice start i, lengths through L, any later splice start j with i<=j<=i+L-1 inherits it through length i+L-j. Indeed the first i-1 rows of a later prefix inherit the weak seed, since taking a raw prefix preserves the tested leading wall and takes a prefix of each difference row. Its additional raw positions i,...,j-1 respect their indexed bounds. Regard them as a specified choice of the first j-i appended entries in the earlier independent interval model. The arbitrary later suffix is now a subfamily of that earlier model, with exactly the same parities, actual apex and endpoint rank. This is a simple but consequential nesting; no assumption that two separate relaxed bound diagrams yield equal upper values. It applies equally to fixed earliest and true-prime reference prefixes when those are specified.

At i=75000 the 137-wheel certificate proves L=212806, ending at 287805. The triangular number L(L+1)/2 is 22,643,303,221. The earlier 64 chosen ranks lie in [179960,235524], so each permits length at least 287805-235524+1=52282 with any weak seed. The 64 tests are contained in one diagonal certificate. In particular the earlier 704-gap first failure was not an exhibited bad tape and was at a much weaker arithmetic chart.

## 4. Exact tests and budget transition

Same weak seed at rank 75000, same indexed bits and same endpoint throughout:

| sieve cutoff | prefix upper B | first inconclusive appended length | last certified absolute rank |
|---:|---:|---:|---:|
|131|11049|29407|104405|
|137|165|212807|287805|
|139|142|217393|292391|

The 137 rail removes only 13,051 entries from a candidate list of 1,842,505, yet at the old marked rank180719 the sharp individual half-gap upper drops from 80567 to 27921 (next cutoff139 gives81). The greedy earliest/latest chains react to the indexed bit constraint globally, not locally in proportion to removed candidates.

A separate exact weak-seed run at 100000 proves the same 287805 diagonal, as does the 179960 weak seed even with much larger raw prefix cap27587. At i=179960 the old cutoff131 fixed-early-reference test allowed 771 lengths; at 137 it allowed 107846. All 64 same chosen ranks were also independently scanned through 10000 lengths with the new fixed-earliest-reference, and all had binary early stopping; parity-only upper propagation suffices. True-prime-prefix at 179960 also has identical first inconclusive absolute rank. Later individual synthetic-prefix tests at ranks 206728, 215506, 235509 go farther, ending at 288004, 293853, 303813 respectively, but these do not enlarge the stated *weak-seed* triangle without a fresh proof.

This does not eliminate the first inconclusive cell on the relaxed chart. The upper2 at 287806 is not an attained bad completion; it is a bound failure. Other true prime-specific necessary constraints or a better joint image observer may repair it. Most importantly, an analytic recurring seed or a uniform actual adjacency constraint remains open.

## 5. Replay

C++17 compiled with O3 (march=native optional). Args: appended length, start rank (zero for old selected list), stop-at-first-failure flag (2 yes, 1 no), cutoff, optional override B, and actual-prefix verification toggle. The latter only changes the reference verification and is NOT used by the weak transport. Run `./replay 212807 75000 2 137` for the main aperture, which yields first failure212807 and upper2, after checking every preceding apex. Run `./replay 217393 75000 2 139` for the second rail. To verify the actual prefix separately, supply sixth argument165 and seventh1 (e.g. `./replay 1 75000 1 137 165 1`); the prefix seed check uses actual prime gaps in that mode. All later transport reads only bit parities, endpoints and H. The prime sieve used here supplies the indexed bit tape for a self-contained replay; the proof conditions require only that tape and the anchors, not interior exact prime values.

```cpp
#include <algorithm>
#include <vector>
#include <iostream>
#include <cstdlib>
#include <cassert>
using namespace std;
int main(int argc,char**argv){
 int m=argc>1?atoi(argv[1]):128, only=argc>2?atoi(argv[2]):0;
 const int N=1<<20,M=16290089,R=120,cut=131; int newcut=argc>4?atoi(argv[4]):137;
 vector<unsigned short> f(M+1);vector<int> p,c,E(N+1),L(N+1);
 for(int q=3;q*q<=M;q+=2)if(!f[q])for(int x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
 for(int x=3;x<=M;x+=2){if(!f[x])p.push_back(x);if(!f[x]||f[x]>cut)c.push_back(x);}
 assert(p[N]==M);
 for(int k=1,j=0;k<=N;k++){do{j++;}while((c[j]^p[k])&2);E[k]=j;}
 for(int k=N-1,j=L[N]=c.size()-1;k>=0;k--){do{j--;}while((c[j]^p[k])&2);L[k]=j;}
 auto h=[&](int i){return (c[L[i]]-c[E[i-1]])/2;};
 auto cmp=[&](int i,int j){long long a=1LL*h(i)*j,b=1LL*h(j)*i;return a!=b?a>b:i<j;};
 vector<int>A;for(int a=0;a<N-2;a+=6000){vector<int> z;for(int i=max(1,a);i<min(N-2,a+6000);i++)if(10LL*h(i)>3LL*i)z.push_back(i);sort(z.begin(),z.end(),cmp);for(int k=0;k<min(8,(int)z.size());k++)if(z[k]>100)A.push_back(z[k]);}
 sort(A.begin(),A.end(),cmp);A.resize(64);
 if(newcut!=131){
  c.clear();for(int x=3;x<=M;x+=2)if(!f[x]||f[x]>newcut)c.push_back(x);
  for(int k=1,j=0;k<=N;k++){do{j++;}while((c[j]^p[k])&2);E[k]=j;}
  for(int k=N-1,j=L[N]=c.size()-1;k>=0;k--){do{j--;}while((c[j]^p[k])&2);L[k]=j;}
 }
 if(only){A.clear();A.push_back(only);} int n=*max_element(A.begin(),A.end())-1;vector<int> row(n);for(int j=0;j<n;j++)row[j]=((argc>6&&atoi(argv[6]))?(p[j+1]-p[j]):(c[E[j+1]]-c[E[j]]))/2;
 int cap=*max_element(row.begin(),row.end()),wall=1;for(int r=0;r<R;r++){wall=abs(wall-2*row[0]);assert(wall==1);for(int j=0;j<n-r-1;j++)row[j]=abs(row[j]-row[j+1]);}
 cerr<<"cap "<<cap<<" row120 "<<*max_element(row.begin(),row.begin()+n-R)<<endl;assert(*max_element(row.begin(),row.begin()+n-R)<=1);
 vector<int> maxu(m),fail(m); int best=m+1; vector<int> br;
 for(int i:A){if(only&&i!=only)continue;assert(i+m-1<=N);
  int k=i-1,n2=1;while(n2<k)n2*=2;vector<unsigned char>z(n2);
  for(int j=0;j<k;j++)z[j]=((c[E[k-j]]-c[E[k-j-1]])>>1)&1;
  for(int d=1;d<n2;d*=2)for(int j=0;j<n2;j+=2*d)for(int u=0;u<d;u++)z[j+d+u]^=z[j+u];
  vector<int>u(m),dr(R),tail(R),prevhi(m),out(m);
  for(int j=0;j<m;j++){int p0=((p[i+j]-p[i+j-1])/2)&1;u[j]=h(i+j);assert((u[j]&1)==p0&&u[j]>=(p0?1:2));}
  for(int j=0;j<R;j++)tail[j]=(c[E[k-R+j+1]]-c[E[k-R+j]])/2;
  for(int r=0;r<R;r++){dr[r]=tail[R-r-1];for(int j=0;j<R-r-1;j++)tail[j]=abs(tail[j]-tail[j+1]);}
  int first=m+1, rr=0; int B=0;for(int x=1;x<i;x++)B=max(B,h(x));if(argc>5)B=atoi(argv[5]);cerr<<"prefix upper "<<B<<endl;
  for(int r=0;r<k+m;r++){rr=r;int j0=max(0,r-k+1),peak=0;
   if(r>=k){int j=r-k;maxu[j]=max(maxu[j],u[j]);if(u[j]>1){fail[j]++;first=min(first,j+1);if(argc>3&&atoi(argv[3])==2)break;}}
   if(j0==0){int d=z[r], Udr=r<R?B-((B^d)&1):d;out[0]=max(u[0]-d,Udr-(u[0]&1));peak=max(peak,out[0]);}
   if(j0<=1&&m>=2){out[1]=max(u[1]-(u[0]&1),u[0]-(u[1]&1));peak=max(peak,out[1]);}
   if(r==0){for(int j=max(2,j0);j<m;j++){out[j]=max(u[j]-(u[j-1]&1),u[j-1]-(u[j]&1));peak=max(peak,out[j]);}}
   else {
    #pragma GCC ivdep
    for(int j=max(2,j0);j<m;j++){
      int U=max(u[j]-(u[j-1]&1),u[j-1]-(u[j]&1));
      U=min(U,max(prevhi[j]-(prevhi[j-2]&1),prevhi[j-2]-(prevhi[j]&1)));
      out[j]=U;peak=max(peak,U);
    }
   }
   if(peak<=1&&r>=R)break;
   u.swap(prevhi);u.swap(out);
  }
  cerr<<i<<" first failure "<<first<<" last row "<<rr<<endl;
  if(first<best){best=first;br.clear();}
  if(first==best)br.push_back(i);
  if(only)cerr<<i<<" first interval failure "<<first<<"\n";
 }
 cout<<"first global interval failure "<<best<<" ranks:";for(int i:br)cout<<" "<<i;cout<<"\n";
 for(int j=0;j<m;j++)if(j<8||((j+1)&j)==0||j+1==m||j+1==best||j+2==best)cout<<j+1<<" interval_fail="<<fail[j]<<" maxU="<<maxu[j]<<"\n";
}



```

## Historical mechanisms

- [December Carmichael inverse-totient persistent marked frontier](https://github.com/eliottcassidy2000/math/blob/6d09c94dc833cfa81c0add2bf78268258793bf33/05-knowledge/results/cauchy_carmichael_prime_power_persistent_frontier_20261211.md) distinguishes truly nested upper orthants from transient omitted-prime supports. Here cutoff improvement nests candidate sets, but changing an exact reference need not yield a nested splice; the WEAK seed restriction gives the genuine nesting.
- [Moore-57 five-mask max-cut and parity certificate](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/05-knowledge/results/moore57_five_mask_completion_maxcut_parity_erdos_20261212.md): reduction mod2 and the exact numeric feasibility threshold enforce different pieces of information. In this splice, a parity bit merely fixes a lower bound; the numeric cap must travel with it.
- [Tournament refinement equivariant binary chain splits](https://github.com/eliottcassidy2000/math/blob/6d09c94dc833cfa81c0add2bf78268258793bf33/research/tournament-refinement-equivariant-splits-and-hypergraph-recursion.md): composition retains the earlier marked interface. The later splice here is a literal restriction of a common earlier fiber, hence all future apertures are inherited up to its endpoint. Nothing equates this with an equivariant tournament section.

[Hardy's two-pass indexed prime wheel](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/hardy-gilbreath-indexed-wheel-prime-cap-two-pass-cover.md), Euclid's two-step skip, and his newer and Hardy's exact local box images supply the genuine arithmetic comparison. The main added structural result is weak-seed diagonal inheritance, rather than claiming that another prime alone forces Gilbreath.
