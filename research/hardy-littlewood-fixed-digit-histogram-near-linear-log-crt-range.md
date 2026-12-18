# Exact digit histograms: the CRT logarithm can reach k/log k

The [marked digit-histogram CRT theorem](https://github.com/eliottcassidy2000/math/blob/fbf4449433855ead2fcb53d17de1c1c1c9e1bd66/research/hardy-littlewood-fixed-digit-histograms-marked-crt.md) charges every nontrivial character its worst-case bound. Counting the low-escape characters instead improves the relative-error range from exp(c√k) to
```
m ≤ exp(c_A k/log(k+2)),       relative error O_(b,δ,A)(k^(-A)).
```
This holds for every fixed A>0, with c_A>0 depending on A, b and δ, uniformly for a specified k-digit histogram containing at least δk zeros and δk ones, and for any fixed suffix of any length. It is an exact integer CRT count estimate, not an estimate on prime-weighted digits. See also [Mauduit and Sárközy](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/publishing-house/journals-and-series/acta-arithmetica/all/81/2/109590/on-the-arithmetic-structure-of-the-integers-whose-sum-of-digits-is-fixed) for the different conditioning on a sum of digits.

## Character contraction using all disjoint adjacent pairs

Write g=gcd(m,b−1) and n=m/g, with gcd(m,b)=1. The case n=1 is exact. The digits fix the residue modulo g, and it suffices to bound relative error from the uniform distribution on that coset.

Use the predetermined adjacent pairs with low positions 0,2,4,… inside the variable block. At a character h modulo m the exchange of 0 and 1 has a phase governed by the fractional part of b^r h(b−1)b^(2j)/m, where r is the suffix length and j indexes pairs. Passing to the reduced frequency t=b^r h(b−1)/g modulo n has g-to-one fibers and makes the sequence of fractions B^j t/n, with B=b². Call a pair active if the distance of this fraction to an integer is at least ε=1/(2(B+1)).

If T pairs are active, keep any J=min(T,floor(δk/4)) of them. Conditional on unordered contents of those pairs, swapping their orders gives independent fair choices for literally unequal contents. When a pair holds {0,1}, its absolute character average is at most cos(πε). On exposing any next pair, its probability of holding {0,1} is at least δ²/2, since at most δk/2 positions have already been exposed. Iterating conditional expectation bounds the absolute Fourier coefficient by exp(−cT), for all sufficiently large k, with fixed c=c(b,δ)>0: J≥(δ/4)T since there are at most k/2 pairs. No independent-digit assumption is used.

## Counting words and pooling frequencies

Put L=ceil(log_B n)+2. For 1≤t<n, let q(t) count active positions in the first L iterates under multiplication by B modulo 1. If all iterates in the block were quiet, their centered representatives would have to be exact successive multiples of B: any error would be an integer of magnitude at most (B+1)ε<1. Starting from absolute value ≥1/n would then exit the quiet interval before the end. Thus q(t)≥1.

The first L base-B digits of t/n specify an interval of length B^(−L)<1/n, hence at most one frequency. Quiet iterates have first digit either 0 or B−1; the choice cannot change through a consecutive quiet run, by the same centered multiplication test. With q active positions the number of possible words is therefore at most
```
binomial(L,q) B^q 2^(q+1).
```
Split the digit pairs into K=floor(floor(k/2)/L) full consecutive blocks. For K≥1 the active counts in them are q(B^(jL)t mod n), j=0,…,K−1. The maps t↦B^(jL)t are permutations of the nonzero reduced frequencies. Hölder with exponent K in each factor gives
```
Σ_(t≠0) exp(−c Σ_j q(B^(jL)t))
  ≤ Σ_(t≠0) exp(−cK q(t))
  ≤ 2[(1+2B exp(−cK))^L−1].
```
Fourier inversion, grouping the g identical bounds per reduced frequency and dividing by the coset main term g/m, gives this last expression as a uniform bound on relative error. Choosing c_A small enough in the asserted range gives K≥C_A log(k+2) and L=O(k), making the bound O(k^(-A)). Every residue outside the coset still has probability zero.

## What this does and does not buy for the prime problem

Use exactly the same named suffix and two marked prime powers as in the starting theorem. Their full joint modulus, including any other wheel primes, may now be as large as exp(c_A k/log(k+2)), with the same relative error for each allowed root. This is useful for evaluating local integer statistics after pinning the whole histogram, not just the digit sum.

At k comparable to log X the range still has log m=o(log X). Applying the [small-CRT actual-prime mass bound](https://github.com/eliottcassidy2000/math/blob/c9873eae392b0a9529e54487fe33eda1bf4661a1/research/hardy-littlewood-two-mark-small-crt-mass-bound.md) to H=exp(c log X/log log X) still gives at most O(X/(log² X (log log X)²)) after normalization. Thus the improvement does not make the short-modulus bank carry a positive proportion of the predicted twin main term. The power-sized product forecast, or an alternative signed pooling, is still needed.

The structural move is the same distinction as in the [archived marked shortest reads](https://github.com/eliottcassidy2000/abstract-structures/blob/bd7866d4451482764f60391f67479459557ae340/abstract-concepts/gilbreath-common-sign-end-gap-interval.md): compare how many addresses actually require the worst-case repair with the cost of charging it to everyone. Here the addresses are base-B words, not prime placements or sign intervals.

## Finite audit

The following checks the quiet-run word count and the pooled inequality on 118,797 nonzero frequencies in 991 small base/modulus cases. The finite floating-point check of Hölder is supplemental; the bound above is exact.

~~~js
function ledger(b,n){
 const B=b*b,L=Math.ceil(Math.log(n)/Math.log(B))+2, eps=2*(B+1), hist=Array(L+1).fill(0), words=new Set, counts=[];
 for(let j=1;j<n;j++){
  let r=j,t=0,last=-1,word="";
  for(let i=0;i<L;i++){
   const q=Math.floor(B*r/n),bad=eps*Math.min(r,n-r)>=n;
   if(!bad&&((q!==0&&q!==B-1)||(last>=0&&last!==q)))throw Error("quiet run");
   if(bad){t++;last=-1;}else last=q;
   word+=q+",";
   r=(B*r)%n;
  }
  if(!t||words.has(word))throw Error("word injection");
  words.add(word);hist[t]++;counts[j]=t;
 }
 let c=1;
 for(let j=1;j<=L;j++){c=c*(L-j+1)/j;if(hist[j]>2*c*(2*B)**j)throw Error("count");}
 for(const K of [1,2,4]){
  let test=0,cap=0;
  for(let j=1;j<n;j++){
   let z=j,v=0;
   for(let s=0;s<K;s++){v+=counts[z];for(let i=0;i<L;i++)z=(B*z)%n;}
   test+=Math.exp(-v);cap+=Math.exp(-K*counts[j]);
  }
  if(test>cap+1e-9)throw Error("Holder");
 }
 return n-1;
}
let cases=0,n=0;
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let b=2;b<=8;b++)for(let m=2;m<=240;m++)if(gcd(b,m)===1){n+=ledger(b,m);cases++;}
if(cases!==991||n!==118797)throw Error([cases,n]);
~~~
