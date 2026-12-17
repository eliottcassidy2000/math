# One Pascal carry reduces to a weighted Newton suffix

**Permanent bound on the actual rooted array.** The same prime prefix through **1,742,539** used by [Hardy's seven-block calculation](https://github.com/eliottcassidy2000/math/blob/e41b0f1a1160f4bb123c8d9e387f634159504cad/research/hardy-gilbreath-multiblock-pascal-tail-mass.md) forces **42,352 odd drivers** on every later right edge, even under arbitrary positive half-gap completions. This uses fifteen aligned blocks rather than seven. The next-gap ceiling is at least 42,353 in half-gap units. At depth 98,304 and beyond the budget is 9,012, enough to protect any earlier driver of height at most 9,013 in the reverse-fold test. It does not prove that the actual next gap fits the ceiling, or bound hotter or deeper drivers.

| Inclusive depth | Seven blocks | Fifteen blocks |
|---:|---:|---:|
| 0 | 39,821 | 42,352 |
| 32,768 | 29,353 | 31,253 |
| 65,536 | 18,124 | 19,794 |
| 98,304 | 7,924 | 9,012 |

The technical result below answers the one-boundary question with a polynomial-in-block-size *per-syndrome* solver, not an enumeration of all possible subsets of XOR generators. It combines [Fermat’s weighted Newton solver](https://github.com/eliottcassidy2000/math/blob/6bf79d0506e8a8086d15c32da1e54e06acf29e72/research/fermat-gilbreath-exact-pascal-suffix-weight-dyadic-recursion.md) with the [finite phase lemma](https://github.com/eliottcassidy2000/math/blob/f99ad96caf38081f63f8b14036f90e7718ae42f3/research/gilbreath-deep-three-block-pascal-and-finite-phase-lemma.md).

## From a one-carry window to two coefficient vectors

Use low lane width P, a power of two. In the reversed parity word, take J≤B consecutive aligned blocks, with B also a power of two. Apply the low-digit subset transform inside each block and fix one low lane u. As in the multiblock expansion, a driver at depth vP+u contributes in precisely the high addresses q+i containing v as a binary submask. Write q=BH+h and v=Br+w with 0≤h,w<B (here r is the upper part of the driver index). The observed pattern splits at one carry into an old side of L=min(J,B−h) rows with addresses h,...,h+L−1, and a new side of R=J−L rows with addresses 0,...,R−1. When there is a carry the upper address goes from H to H+1.

At each w, a contributing driver has upper-submask eligibility either on both sides, on the old side only, on the new side only, or on neither. Aggregate its two contributions as x_w,y_w. The relaxed allowed sets in the finite-phase lemma are realized **simultaneously** on this window by taking H=5: upper-mask 0 or 4 hits both, 1 hits the old side only, and 2 the new side only. These same upper masks can be reused in different low lanes because the actual driver addresses differ. Thus, after minimizing over the unknown upper part of the aligned address, the phase price below is exact for these block equations; it need not be attainable with every other equation in the prime anchor.

To count only drivers at depth ≥kP, where 0≤k≤B, a shallow driver occurs precisely at upper mask zero with w<k. It is free and hits both sides. For w≥k the least price of (x_w,y_w) is the Boolean OR: any nonzero pair costs one. For w<k the least price is their XOR: a disagreement costs a positive driver but a common one can be supplied by the free driver. If there is no new side, ignore y and the same minimization works with y left unconstrained.

## Solve the new side first

Let Z be the self-inverse subset Pascal transform on a consecutive word starting at index zero. The new-side equations specify (Zy) on the entire prefix of length R. Consequently they fix y_0,...,y_(R−1) by triangular inversion. For every remaining w, y_w may be chosen to minimize its local price with x_w fixed. The resulting problem has a separate pair of costs c0(w),c1(w) at each coordinate of x, and prescribed (Zx) on indices h,...,h+L−1. No x at a larger index enters those equations. The unspecified first h Newton coordinates generate exactly the code K_h of Fermat's weighted minimizer, on the truncated word of length h+L. Taking the inverse transform of the observed part padded by h zeros gives one particular x; its shift converts the objective to that weighted K_h minimum. The subset transform plus the weighted recursion use O(B log B) operations per lane and phase without a 2^J table. A table can still be faster when many lanes reuse the same short syndrome.

The outer alignment scan takes its minimum *after* summing lane costs, since the phase is shared by every lane. The two decompositions above price the same drivers and must not be added.

## C++17 replay

The replay uses the finite phase price above at k=0,4,6 for seven blocks and k=0,4,8,12 for fifteen. The four new values have minimizing (low alignment, high phase) (6462,9), (3986,11), (1149,5), and (3627,3).

```cpp
#include <bits/stdc++.h>
using namespace std;
using U=uint16_t;
int cost(int B,int J,int k,int h,int Z){
 int L=min(J,B-h),R=J-L,N=h+L,Q=1;while(Q<h)Q*=2;
 int a[32]={},b[32]={},w[32]={},y[32]={};
 for(int r=0;r<L;r++)w[h+r]=(Z>>r)&1;
 for(int r=0;r<R;r++)y[r]=(Z>>(L+r))&1;
 for(int d=1;d<N;d*=2)for(int r=0;r<N;r++)if(r&d){w[r]^=w[r-d];if(r<R)y[r]^=y[r-d];}
 for(int r=0;r<N;r++){
  int x=w[r],z=y[r],i=r&(Q-1);
  if(r<k){if(r<R){a[i]+=x^z;b[i]+=x^z^1;}}
  else{a[i]+=x|z;b[i]+=(x^1)|z;}
 }
 for(int j=h;;){
  if(j==0||j==Q){int z=0;for(int r=0;r<Q;r++)z+=j?min(a[r],b[r]):a[r];return z;}
  int H=Q/2;
  if(j<=H){for(int r=0;r<H;r++){a[r]+=a[r+H];b[r]+=b[r+H];}}
  else{for(int r=0;r<H;r++){int x=a[r],y=b[r];a[r]=min(x+a[r+H],y+b[r+H]);b[r]=min(x+b[r+H],y+a[r+H]);}j-=H;}
  Q=H;
 }
}
void run(int P,int J,int B, vector<int> ks){
 const int lim=2000000,N=131072;vector<bool> sieve(lim+1);vector<int> ps;
 for(int p=2;p*p<=lim;p++)if(!sieve[p])for(int q=p*p;q<=lim;q+=p)sieve[q]=1;
 for(int p=3;p<=lim&&ps.size()<N;p+=2)if(!sieve[p])ps.push_back(p);
 assert(ps.size()==N&&ps.back()==1742539&&(J+1)*P<=N);
 vector<U> g(N-1),a(P);for(int i=0;i<N-1;i++)g[N-2-i]=((ps[i+1]-ps[i])>>1)&1;
 for(int i=0;i<P;i++)for(int j=0;j<J;j++)a[i]|=g[j*P+i]<<j;
 for(int d=1;d<P;d*=2)for(int i=0;i<P;i++)if(i&d)a[i]^=a[i-d];
 const int S=1<<J;vector<vector<unsigned char>> ct;
 for(int k:ks)for(int h=0;h<B;h++){vector<unsigned char> v(S);for(int z=0;z<S;z++)v[z]=cost(B,J,k,h,z);ct.push_back(move(v));}
 vector<int> hist(S),present(P);vector<array<int,3>> best(ks.size(),{INT_MAX,0,0});
 for(int s=0;s<P;s++){
  int m=0;for(U r:a)if(hist[r]++==0)present[m++]=r;
  for(int k=0;k<(int)ks.size();k++)for(int h=0;h<B;h++){
   const auto&t=ct[k*B+h];int cost=0;
   for(int i=0;i<m;i++){int r=present[i];cost+=hist[r]*t[r];}
   if(cost<best[k][0])best[k]={cost,s,h};
  }
  for(int i=0;i<m;i++)hist[present[i]]=0;
  if(s==P-1)break;
  U high=a.back();for(int j=0;j<J;j++)high^=(g[s+j*P]^g[s+(j+1)*P])<<j;
  for(int i=0;i<P-1;i++)a[i]^=a[i+1];a.back()=high;
 }
 cout<<P<<' '<<J<<' '<<ps.back()<<endl;
 for(int k=0;k<(int)ks.size();k++)cout<<ks[k]<<' '<<best[k][0]<<' '<<best[k][1]<<' '<<best[k][2]<<endl;
}
int main(){run(16384,7,8,{0,4,6});run(8192,15,16,{0,4,8,12});}
```
