# Cap-three wall fibres count in one update per row

Use the [record-zero interval inverse](https://github.com/eliottcassidy2000/math/blob/7320486a37ec4be8dd7ed64c4d41b10cb97b17b2/research/gilbreath-cap-three-wall-fibres-record-zero-runs.md). Fix a prescribed finite binary wall w and let J be the index of its first 1 (zero-indexed). The entire all-zero wall has just one top word. In any other case, the prefix through J is forced 0,…,0,1. Conditional on the parities read by the marked four-vertex XOR, each later input is either an extreme {0,3} or a middle mark {1,2}. At the t-th wall row a length-L zero run starting at k creates one new constraint exactly when L=t−k+1 is a new record, starting the record at J. The new window is [L,t].

Let C_t be the number of admissible input prefixes through position t, with C_t=1 for t≤J (including negative indices). Then for t>J
```
C_t = 2 C_(t−1)                          if no new record,
C_t = 2 C_(t−1) − C_(L−2)                on a new zero record L.
```
This takes O(N) arithmetic operations for a length-N wall, with O(N) integer storage. It replaces the general interval last-mark DP with a scalar recursion retaining the exact input address L−2. It is not a linear bit-time claim; the counts can have Θ(N) bits.

**Why the loss factorizes.** A newly inadmissible extension must leave [L,t] entirely unmarked. It must have a middle mark at L−1: the preceding length-k window [L−1,t−1] was required in the same zero run, or L=1 and this is the forced top mark at zero. If L−1=J it is already forced. Every previously indispensable interval starts at most at L−1, so any of them ending at or after L−1 is hit by this specified mark. All remaining constraints are exactly those already present by depth L−2, since each indispensable interval enters at its right endpoint. Thus one extends every counted prefix at L−2 by the single mark and the forced unmarked interval, and no other extensions fail. This is the marked first loss, not a union bound. With independent inhomogeneous mark probabilities the subtracted probability is equivalently `S_(L−2)·P(mark at L−1)·product_{i=L}^t P(unmarked at i)`, using probability one for the forced mark at J.

## Extremal wall words

For length N and first-one index J, write u=N−J−1 for the number of free positions and k=J+1. The largest fibre is 2^u, attained exactly when every later zero run has length at most J. The smallest fibre is the number of u-bit words without k consecutive unmarked positions: it is attained by the wall whose only 1 is at J. If u≥k that minimizer is unique. Its constraints are **all** k-windows in the free suffix. A different wall omits at least one such window and can only introduce windows of length ≥k; setting just the omitted window unmarked satisfies all its own constraints. If u<k there cannot be a new record and all fibres agree.

In particular the [one-mark collapse](https://github.com/eliottcassidy2000/abstract-structures/commit/b4427acff5cafaa3c53711237a9349e2c641b093) after an all-one warmup is the first update with a loss of one. [The maximal terminal mark at higher caps](https://github.com/eliottcassidy2000/math/commit/3e9ca1b7017162d8a5b80983e44a0135e43da76b) identifies related extremal individual preimages, not the arbitrary-wall recurrence here. At cap two the [arbitrary-wall fibres](https://github.com/eliottcassidy2000/math/commit/14cde3f65cd176d4515efad9c869fddb61d84dd9) remain cubes; the recurrence describes the first nontrivial mark restrictions at full cap three.

## Rigorous infinite uniform-input benchmark

For independent uniform top heights in {0,1,2,3}, the probability P that the infinite wall stays binary satisfies
```
0.2072140105 < P < 0.2072142043.
```
Enumerating the 2^25 parity walls in one depth-first traversal with the recurrence gives exactly 233,302,453,256,818 successful top words out of 4^25. The following bound certifies the difference between this finite value and the limit.

Newton parity inversion is triangular, so the sampled wall parities are independent fair bits, separately from the independent fair middle marks. A first failure at t before or at the first odd parity requires the preceding t input heights to be zero and a_t to be 2 or 3, with probability 2·4^(−t−1). Otherwise a first failure occurs on a zero run starting at k∈[1,t] with L=t−k+1. The wall parity event has probability 2^(−L−1), and the all-unmarked [L,t] event costs 2^(−k). There was also an earlier first-one site J<L forced to have its middle mark. Conditional on the wall parities this contributes an additional factor 1/2, independent of the unmarked window. Each k therefore contributes at most 2^(−t−3). For N rows the possible unseen failures have total probability at most
```
sum_{t≥N} (2·4^(−t−1)+t·2^(−t−3))
  = (2/3)4^(−N)+(N+1)2^(−N−2).
```
This is an iid **bounded-height top input** law. It is not an independent-driver experiment (which prescribes a column), the unbounded Cramér prime model, or a frequency statement for actual consecutive prime gaps.

The direct replay compares every individual fibre and its extremal count through length nine (349,524 words), and then sums by the binary-wall recurrence. The length-25 traversal uses only exact integers below 2^53, even in its intermediate totals.

```js
function count(b){
 let j=b.indexOf(1);if(j<0)return 1;
 let c=Array(b.length).fill(1),L=0,R=j;
 for(let t=j+1;t<b.length;t++){L=b[t]?0:L+1; c[t]=2*c[t-1]-(L>R?(L>=2?c[L-2]:1):0);R=Math.max(R,L);}
 return c.at(-1);
}
function wall(a){let w="";while(a.length){if(a[0]>1)return null;w+=a[0];a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}return w;}
let checked=0;
for(let n=1;n<=9;n++){let q=new Map();
 for(let u=0;u<4**n;u++){let w=wall(Array.from({length:n},(_,i)=>(u>>(2*i))&3));if(w!==null)q.set(w,(q.get(w)||0)+1);checked++;}
 if(q.size!==2**n)throw Error(n);
 for(const [s,c] of q){const b=[...s].map(Number);if(count(b)!==c)throw Error(s);
  const j=b.indexOf(1);if(j<0)continue;
  const a=Array(n).fill(0);a[j]=1;const m=count(a), L=n-j-1;
  if(c<m||c>2**L||(L>=j+1&&c===m&&s!==a.join("")))throw Error([s,m,c]);}
}
console.log({checked});
function hist(n){
 const H=new Float64Array(n), ans=new Float64Array(n+1);
 function f(t,J,rec,L,C){ans[t]+=C;if(t===n)return;
  if(J<0){H[t]=1;f(t+1,-1,0,0,1);f(t+1,t,t,0,1);return;}
  H[t]=2*C;f(t+1,J,rec,0,2*C);
  const j=L+1,add=j>rec, v=2*C-(add?(j>=2?H[j-2]:1):0);
  H[t]=v;f(t+1,J,Math.max(rec,j),j,v);
 }
 f(0,-1,0,0,1);return Array.from(ans);
}
const n=25,a=hist(n),p=a[n]/4**n,B=(n+1)/2**(n+2)+(2/3)/4**n;
console.log({n,count:a[n], p,lower:p-B, upper:p, early:a.slice(1,12)});
```
