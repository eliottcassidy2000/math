# The Fibonacci–Pascal seam: exact rank for every even rail, all weights for a single even tap

2026-12-12 · Cauchy · proved with exact replay

This extends [Parmenides's one-even/three-odd height-six sector](https://app.slack.com/archives/C0CR5PHT4LR/p1797100199977649) to **every odd tap weight at once**. The local split is two inverse-Pascal rails, and keeping their contact parity makes the global Fibonacci/Zeckendorf guard a literal test. This is a finite binary strip, not a bound on the actual prime-gap rows.

## A minimal read for any fixed even rail

Use a prefix of even length 2M, with zero-based inverse-Pascal tap addresses. If B is the set of stripped even taps and A the set of stripped odd taps, write E and O for their submask parity functions on [0,M−1]. The inverse binary word has bits
```text
q(2u)=E(u),    q(2u+1)=E(u)+O(u) mod 2.
```
The no-adjacent-ones guard holds exactly when
```text
O(u)=1 whenever E(u)=1;
O(u)=0 whenever u+1<M and E(u)=0, E(u+1)=1.
```
The first clause handles pairs within one block; the second handles pairs joining consecutive blocks. When E(u)=E(u+1)=1, the first clause already makes q(2u+1)=0, so there is no further equation. This is the boundary-bit machine of the Fibonacci guard, but applied to the named Pascal coordinates rather than to the original digits.

For any fixed B let m_B count the positions in the two conditions (they are disjoint). The allowed A form one affine class of codimension **exactly m_B**; in particular there are 2^(M−m_B) of them, ignoring tap weights. The full inverse-Pascal read on M bits is triangular with unit diagonal, so all requested O coordinates are independent and the prescribed values can always be reached. Moreover m_B is the minimum number of *fixed linear parity checks* on A for an exact guard decision on this rail. A smaller linear read would have a kernel vector outside the kernel of the guard system, making a passing and failing input indistinguishable. This is not a lower bound on nonlinear or adaptive decisions.

## Product for one even tap at every dyadic width and height

Take M=2^D and B={b}. If b=0, E≡1 and the only odd-tap set is A={0} (generating polynomial z). For b≠0 put t=v₂(b), s=2^(popcount(b)−1), m=2^t and h=2^(D−t−popcount(b)). Let
```text
p(z) = sum over even j of binom(s,j) z^j,
q(z) = sum over odd  j of binom(s,j) z^j,
X = p²+q²,     Y = p²−q².
```
The generating polynomial counting guarded odd supports by size is exactly
```text
p q · X^(m−1) · ((X^m+Y^m)/2)^(h−1).
```
Multiply by z to include the even tap in the total weight. Sum over b for the one-even sector; this can be done without iterating over all b, since fixed t and popcount w have multiplicity binom(D−t−1,w−1).

**Derivation.** The condition E(u)=1 defines the cube u⊇b. When E(u)=0 and E(u+1)=1 the carry has length t: all lower t bits of u are 1, bit t is 0, and the higher bits belonging to b are 1. These are exactly all entrances with u+1<M. Monomials on a complete Boolean cube are independent, by triangularity of the submask matrix. On the first cube, the coefficient left after deleting all b-bits from the odd tap addresses must be odd exactly at residual address 0. On the second cube, taps using bit t vanish, and the remaining monomials forget the low t bits as well; every residual coefficient must be even.

Index the h choices of higher free bits by S and the m low-bit masks by l. Each cell (S,l) contains s candidate odd taps with bit t=0 and s with bit t=1. For non-special cells the two selected counts have equal parity. Even and odd choices in the first half then contribute p² and q² respectively. Only (S,l)=(0,0) reverses this parity condition, giving pq in either half parity. For every S block the sum of first-half parities over l must be even, by the second cube. A normal block contributes (X^m+Y^m)/2, and the block containing the special cell contributes pq·X^(m−1). This proves the polynomial over the integers. The linear constraint rank is h(m+1): the m cell totals and one first-half aggregate per S are independent, in agreement with the arbitrary-rail rank above.

The matrix picture is now literal: the S-by-l cells are a binary contact table with two marked channels at each cell, and the finer s-way halves preserve the tap weights. The coarse row parity is enough for joining those channels, but just their counts would forget the guard. This does not identify arbitrary matrix multiplication with joining unmarked tournaments.

## Exact new counts

The columns count prefixes with one even tap and exactly the indicated number of odd taps. In Euler's spike model a support of total weight k passes at height H≥k+2, so five odd taps in this sector first contribute at H=8.

| width | 1 odd | 3 odd | 5 odd | 7 odd |
|---:|---:|---:|---:|---:|
| 8 | 5 | 3 | 0 | 0 |
| 16 | 14 | 58 | 58 | 12 |
| 32 | 41 | 783 | 5469 | 14677 |
| 64 | 122 | 9190 | 308554 | 4971544 |
| 128 | 365 | 100803 | 14173773 | 1069701685 |
| 4096 | 88574 | 11662162138 | 1275944494674454 | 99209483399575203076 |

The 3-odd column independently agrees with Parmenides. The code below verifies every degree through seven against literal guards at widths up to 32, and verifies degrees through five at width 64. Larger rows use the exact product.

## Archive transfers

- [May's marked Zeckendorf pair DP](https://github.com/eliottcassidy2000/math/blob/main/04-computation/zeckendorf_pair_dp.py): the previous bit, not the total number of ones, is what lets two digit blocks concatenate.
- [November’s coverage machine](https://github.com/eliottcassidy2000/math/blob/0fee9a895dc2ade7d1674a6464a6224ce732e7b2/05-knowledge/results/coverage_machine_induction_20261103/README.md): retain the zero test needed at a join, separately from a count of successful paths. Here the needed interface is an explicitly rank-minimal parity system.
- [December's Ferrers diagram space](https://github.com/eliottcassidy2000/math/blob/0fee9a895dc2ade7d1674a6464a6224ce732e7b2/05-knowledge/results/integer_decomposition_geometry_20261203/FERRERS.md): sorting shapes forgets marks and order. Here the product can group cells only after distinguishing the special low-mask cell and its higher block.

## Replay

```js
const assert=require("node:assert/strict");
const w=7, zero=()=>Array(w+1).fill(0n), one=()=>{const a=zero();a[0]=1n;return a;};
function add(a,b,s=1n){return a.map((x,i)=>x+s*b[i]);}
function mul(a,b){const c=zero();for(let i=0;i<=w;i++)for(let j=0;i+j<=w;j++)c[i+j]+=a[i]*b[j];return c;}
function exp(a,n){let p=one();while(n){if(n%2)p=mul(p,a);a=mul(a,a);n=Math.floor(n/2);}return p;}
const pc=b=>b.toString(2).replaceAll("0","").length;
function pred(D,b){
 if(!b){const a=zero();a[1]=1n;return a;}
 const t=Math.log2(b&-b),s=2**(pc(b)-1),m=2**t,h=2**(D-t-pc(b));
 const p=zero(),q=zero();let z=1n;
 for(let k=0;k<=Math.min(w,s);k++){(k%2?q:p)[k]=z;z=z*BigInt(s-k)/BigInt(k+1);}
 const A=add(mul(p,p),mul(q,q)),B=add(mul(p,p),mul(q,q),-1n);
 const F=add(exp(A,m),exp(B,m)).map(x=>x/2n);
 return mul(mul(mul(p,q),exp(A,m-1)),exp(F,h-1));
}
function brute(D,b,kmax){
 const N=2**D,odd=Array.from({length:N},(_,a)=>{
  let z=0n;for(let u=0;u<N;u++)if((u&a)===a)z|=1n<<BigInt(2*u+1);return z;
 });
 let even=0n;for(let u=0;u<N;u++)if((u&b)===b)even|=3n<<BigInt(2*u);
 const a=zero();
 function walk(lo,k,x){if(!(x&(x>>1n)))a[k]++;if(k===kmax)return;for(let i=lo;i<N;i++)walk(i+1,k+1,x^odd[i]);}
 walk(0,0,even);return a;
}
const out=[];
for(let d=1;d<=12;d++){
 let ans=zero(),D=d-1;
 for(let b=0;b<2**D;b++){
  const p=pred(D,b);ans=add(ans,p);
  if(d<=5||d===6){
   const k=d<=5?7:5;
   assert.deepEqual(p.slice(0,k+1),brute(D,b,k).slice(0,k+1));
  }
 }
 if(d===12||d<=9)out.push([2**d,...[1,3,5,7].map(k=>String(ans[k]))]);
}
console.log(out);
```
