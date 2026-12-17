# Which leading reset failures survive forgetting the driver order?

**PROVED for folded driver words, plus finite prime-subsequence replays.** Start from the [two-omission wall at 73](https://github.com/eliottcassidy2000/math/blob/652f2863102277ee2542afd37fc52eabed34a6f7/research/gilbreath-leading-wall-one-omission-census-and-two-omission-reset.md) and the [twin-then-four wall at 107](https://github.com/eliottcassidy2000/math/blob/d2fff958900bed4b9b7dcca4c754a0ed133ec306/research/gilbreath-twin-then-four-does-not-preserve-reset.md). Both are inside the same kind of scalar reset cap. Only the first fails for *every reordering* of its even drivers.

## Exact multiset lower envelope

Let g≥0 be the entering gap and let c_1,…,c_k be a multiset of nonnegative drivers. Fold by x↦|x−c_j|, in an order of your choice. The least possible final folded height is

    δ(g;c) = min_{ε_j ∈ {−1,1}} |g + Σ ε_j c_j|.

Every fold output is of that form by unwinding the signs; the coefficient of g can be normalized to +1 because of the outer absolute value. Conversely take an optimal signed sum. Start the signed partial sum at g. Whenever the sum is positive choose a remaining negative term; when negative choose a remaining positive term; when zero take either. Ignore zero terms until the end. If a nonzero partial sum ever had only same-sign nonzero terms left, its magnitude plus all remaining magnitudes would be the final discrepancy. Flipping any one remaining sign would strictly decrease the absolute final sum, since its own size is strictly between zero and that discrepancy. This contradicts optimality. Thus the schedule exists all the way, and the evolving unsigned fold is exactly the absolute signed partial sum. This is a constructive minimum, not a claim that every signed discrepancy is attainable.

In the wall setup all these quantities are even and the final driver 1 is kept last. The least wall height over permutations is therefore max(1,δ−1). Equivalently, with S=Σc_j, some ordering succeeds iff a subset sum of the c_j lies in {(g+S−2)/2,(g+S)/2,(g+S+2)/2}. This is an exact finite subset-sum baseline. If the test fails, no ordering is safe. If it passes, the **actual order** still needs a certificate. For example, starting at g=2, the orders (2,2,6) and (6,2,2) give walls 3 and 1. The [fixed-count Pascal subset-sum read](https://github.com/eliottcassidy2000/math/blob/da41dfe61381c0a0cbbdf07a2085a511f08a48ff/research/gilbreath-pascal-cycle-fixed-count-erdos-distinct-subset-sums.md) is an analogous additive encoding of choices, but there the choices are cycle flips, not legal schedules for nested absolute folds.

## Two different in-cap holes

- **At 73**, with 59 and 67 omitted, g=2 and the nonzero even drivers before the final 1 are (10,2,2). The minimum discrepancy is 4, so every ordering gives wall at least 3. The marked order attains 3. The cap is 16; there is no contradiction, since a cap is not a subset-sum test.
- **At 107**, with the older omissions in the source's 101-prefix, g=4 and the nonzero even drivers are (2,46,22,10,4,2), with cap 88. The actual order gives wall 5. But the order (46,22,10,4,2,2) takes 4→42→20→10→6→4→2, so the final 1 restores wall 1. Here the multiset test passes and the actual order fails.

The reordered words are alternative algebraic schedules, not claimed to be right edges of some consecutive-prime prefix. An induction for actual primes needs both a genuine-prefix estimate preventing subset-sum holes at the incoming gap and control of the named fold order when a safe schedule exists. The older [largest hole certificate](https://github.com/eliottcassidy2000/math/blob/43638b134e9e41a14c90efe0dca22bc103bb4148/research/gilbreath-terminal-reset-necessity-and-last-height-three-hole.md) measures the actual ordered map; it is not replaced by this relaxation.

## Exact finite checks

- Exhaustive verification of the multiset minimum: **7,392** cases, with 0–6 drivers drawn from {0,2,4,6,8,10}, and even entering gaps 0–14; checked every subset sign assignment and every driver permutation.
- The two-omission census from the linked source extends from 997 to prime **5,987**. **300,707** admissible pairs, **77,879,783** appends after both omissions. The same nine first failures occur; the first eight occur immediately and over cap, and the 73 witness remains the only delayed or in-cap failure. Keeping 2 and 3 and having a unit wall prior to the second omission are part of this census. At 997 the independent replay recovers 12,887 pairs and all nine original exceptions; at 3,191 it checks 98,797 pairs. No result here rules out a later exception or settles the unedited wall.

<details><summary>C++ omission census (default sieve endpoint 6,000)</summary>

```cpp
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
static inline int append(int* e,int l,int v){for(int k=0;k<l;k++){int x=v-e[k];e[k]=v;v=x<0?-x:x;}return e[l]=v;}
int main(int argc,char** argv){
 int N=argc>1?atoi(argv[1]):6000;
 vector<int>P;vector<bool> comp(N+1);
 for(int i=2;i<=N;i++)if(!comp[i]){P.push_back(i);for(int j=i*i;j<=N&&j>0;j+=i)comp[j]=true;}
 int L=P.size();vector<int> R(L),A(L),B(L),T(L);
 long long pairs=0,app=0;int hits=0,delayed=0,inside=0;
 for(int a=0;a<L;a++){
  if(a>=2&&a+1<L){
   A=R;
   for(int b=a+1;b<L;b++){
    if(b+1<L){
     B=A;++pairs;
     for(int j=b+1;j<L;j++){
      ++app;int l=j-2,x=append(B.data(),l,P[j]);
      if(x!=1){
       T.assign(L,0);int len=0;for(int k=0;k<j;k++)if(k!=a&&k!=b)append(T.data(),len++,P[k]);
       int c=2,whole=1;for(int k=l-2;k>0;k--){if(T[k]>c)whole=0;c+=T[k];}
       int g=P[j]-T[0];++hits;delayed+=j>b+1;inside+=g<=c;
       printf("pair %d %d %d %d %d %d %d %d\n",P[a],P[b],P[j],x,j-b-1,g,c,whole);
       break;
      }
     }
    }
    int x=append(A.data(),b-1,P[b]);if(x!=1){printf("single %d %d %d %d\n",P[a],P[b],x,b-a-1);break;}
   }
  }
  append(R.data(),a,P[a]);
 }
 printf("total %d %d %lld %lld %d %d %d\n",P.back(),L,pairs,app,hits,delayed,inside);
}

```

</details>


## A three-step delay after a residue-preserving edit

The [single-gap shock audit](https://github.com/eliottcassidy2000/math/blob/427f32e3b36f5558800c1b508a826d899a39ae96/research/gilbreath-leading-wall-all-positive-mod4-single-gap-shocks-through-997.md) finds powers-of-two delays in its prime-based sample. A genuinely non-power-of-two delay already occurs on an increasing, **synthetic** anchored odd tape:

    base  2,3,5,9,13,21,23,31
    edit  2,3,5,9,17,25,27,35

Every base wall past the initial 2 is one. Adding 4 from 13 onward changes just one gap and no mod-4 labels. The affected walls are (1,1,1,3), for a delay of three *after* the first affected append. It is the smallest terminal label among shortest base tapes admitting this delay, with no terminal or shock-size cutoff. To see exhaustiveness, invert the original folds at apex one to enumerate all base tapes of length ≤8, preserving the anchors 2,3. Then invert at the first affected append too; any delayed witness must lie in that finite inverse set. The replay returns 0 such edits through length seven and 17 at length eight, with unique least base terminal 31.

```js
const add=(e,p)=>{let a=[];for(const b of e){a.push(p);p=Math.abs(p-b);}a.push(p);return a;};
function inv(e){
  let s=new Set([1]);
  for(const b of [...e].reverse()){
    const x=new Set();
    for(const y of s){x.add(b+y);if(b>=y)x.add(b-y);}
    s=x;
  }
  return [...s].filter(x=>x>e[0]&&(x&1));
}
let B=[[[2],[2]]], sizes=[], hits=[];
for(let n=2;n<=8;n++){
  B=B.flatMap(([a,e])=>inv(e).map(x=>[[...a,x],add(e,x)]));sizes.push(B.length);
  for(const [a] of B){
    const j=n-4;if(j<2)continue;
    let p=[];for(let i=0;i<j;i++)p=add(p,a[i]);
    for(const q of inv(p)){
      const h=q-a[j];if(h<=0||h%4)continue;
      let e=p,H=[];
      for(let i=j;i<n;i++){e=add(e,a[i]+h);H.push(e.at(-1));}
      if(H.slice(0,3).every(x=>x===1)&&H[3]!==1)hits.push([a,j,h,H]);
    }
  }
}
if(String(sizes)!=="1,1,2,6,27,180,1786"||hits.length!==17||
   hits.some(([a])=>a.length<8)||Math.min(...hits.map(([a])=>a.at(-1)))!==31)throw Error("replay");
```
