# Exact widths for every power-of-two run count in Rule 210's frozen-block carrier

In the [frozen-block carrier](https://github.com/eliottcassidy2000/math/blob/f6b37f0a015de8217291221fedb99e88656e1ff6/research/wolfram-rule210-complete-two-run-ancestry.md), the number of one-runs is the Hamming weight of a polynomial P over F₂ with constant coefficient 1. Having a depth-d finite ancestor within this carrier is equivalent to (1+X)^d dividing P. Taking the fixed right block to have length one makes the physical span 2 deg P+1.

For **every** k≥1 and d≥1, the minimum degree at exactly 2^k runs is the smallest integer n≥d with precisely k set bits. A minimizer is P=(1+X)^n. This includes the shortest two-run staircase, and gives a boundary correction to the original four-run formula. For four runs, write T for the largest power of two at most d and U for the least power of two at least max(1,d−T). If U<T the degree is T+U. If U=T it is instead 2T+1: the product with U=T collapses to two terms. For example d=7 needs degree 9 and physical span 19, not degree 8 and span 17. The same boundary formula gives degree 3 for d=1. No claim is made outside the named carrier.

## Minimum-weight lemma

For any nonempty set J of nonnegative exponents, the span of the polynomials (1+X)^j, j in J, has minimum nonzero weight min 2^popcount(j) over j in J. Indeed take the highest dyadic split T, and write a polynomial in the span as A+(1+X)^T B, where A and B have degrees below T and each uses the corresponding lower set of exponents. Its coefficient vector in two blocks is (A+B,B). If A is nonzero the total weight is at least wt(A) by the triangle inequality; if A is zero it is twice wt(B). Apply induction in each half. The bound is attained by a basis polynomial.

## Exact power-of-two weight

Fix an upper degree N; the allowed polynomials are exactly the span with exponents d through N (the binomial basis is triangular by degree). If there is an exponent of popcount k in that interval the corresponding basis polynomial has weight 2^k and constant term 1.

For the converse, use induction on N and split at T=2^m, its highest power of two. If d≥T, every allowed polynomial is (1+X)^T B, so divide out and halve the weight; apply induction to [d−T,N−T]. If d<T and 1≤k≤m, the **largest** exponent below T of popcount k is T−2^(m−k). If d is at most this exponent the interval already contains an answer. Otherwise every exponent in [d,T−1] has popcount greater than k (its top k bits are all 1 and its remaining bits are not all zero). The lower block A in the split, if nonzero, has weight strictly above 2^k by the lemma; it cannot contribute to a polynomial of the desired total weight. Therefore A=0 and again halve the weight of B, now applying induction to [0,N−T]. If k>m, a two-block vector can have the required weight only in the full-capacity case k=m+1, N=2T−1; that exponent already has the right popcount. Weight one is immediate since any monomial has multiplicity zero at 1. This proves necessity even without requiring a constant term; the displayed minimizer then has the required constant term.

## Finite check

This checks every binary coefficient vector with constant term 1 through degree 20, and every depth/profile for weights 2,4,8,16 whose optimum is within the range. The butterfly transform computes P(1+Y); the least occupied degree is its multiplicity.

```js
const W=21, ans=Array.from({length:W},()=>Array(W+1).fill(Infinity));
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const masks=[];
for(let h=1;h<W;h*=2){let m=0;for(let i=0;i<W;i++)if(i&h)m|=1<<i;masks.push([h,m]);}
for(let x=1;x<(1<<W);x+=2){
 const deg=31-Math.clz32(x),w=pop(x);
 if(![2,4,8,16].includes(w))continue;
 let y=x;for(const [h,m] of masks)y^=(y&m)>>h;
 const mult=31-Math.clz32(y&-y);
 for(let d=1;d<=mult;d++)ans[d][w]=Math.min(ans[d][w],deg);
}
for(const w of [2,4,8,16])for(let d=1;d<W;d++){
 const k=Math.log2(w);let n=d;while(n<W&&pop(n)!==k)n++;
 if(ans[d][w]!== (n<W?n:Infinity))throw Error([w,d,n,ans[d][w]]);
}
```

This is an additive Pascal-control theorem, not a claim about Rule 30's center.


## Rigidity at the first width

The shortest normalized polynomial is **unique**. At its first degree N, no admissible exponent of popcount k lies in the lower dyadic half. For k≤m the same minimum-weight argument therefore forces A=0, even when d<T. Thus every minimizing polynomial must be (1+X)^T times a minimizer at the reduced depth and weight. If k>m the full-capacity vector is uniquely all ones, and weight one is uniquely 1 at its minimum degree. Induction shows that the sole minimizer is (1+X)^N. In the frozen carrier with shortest physical span, the fixed right block also has forced length one. Thus the unique shortest pattern up to translation is the Lucas submask pattern of N, in every depth and power-of-two run class.
