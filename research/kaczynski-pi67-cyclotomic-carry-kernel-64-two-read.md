# Cyclotomic carry kernels and optimal 64-context two-digit observer for a 6/7 tail

This extends [the 12321π two-read 64→42 observer](https://github.com/eliottcassidy2000/math/commit/40211b289e3b065506e72614706b47c8a708dae9) and [the anchor-lag and four-state carry graph](https://github.com/eliottcassidy2000/math/commit/7e970c6d9656cc1891b6bf5a8598e7c8345b670b). It gives an all-order lossless multiplicative dictionary, not a proof that π has a forbidden late digit.

## A general carry-free polynomial and its exact ambiguity

Assume a real x has an eventual 6/7-only decimal tail. Removing the integer prefix and six baseline gives bits b_i. If a positive integer Q has decimal coefficients a_0,...,a_d (lowest digit first), with a_0,a_d>0, Σa_j<=9, and 3|Q, then its tail under multiplication by Q is exactly the convolution

    c_i = Σ_(j=0)^d a_j b_(i+j).

Indeed the baseline 6Q/9 is an integer; the finite prefix becomes an integer after sufficiently many decimal shifts; and the coefficient sums do not cross 9. For irrational x there is no noncanonical eventually-nine ambiguity. The formal bitstream identity holds with the specified expansion for rational endpoints as well.

Put P(z)=Σ a_j z^j. **The infinite bitstream observer has a collision iff P has a cyclotomic factor.** Moreover every collision difference δ_i∈{−1,0,1} is exactly periodic from its first letter, and its Fourier frequencies have orders belonging to the cyclotomic factors of P.

Proof: equal outputs imply Σ a_j δ_(i+j)=0. With a_d≠0 the next term is determined by the preceding d terms, and with a_0≠0 the preceding term is determined by the next d. Thus the partial finite graph on ternary d-windows is injective as well as deterministic, so an infinite path is periodic with no initial tail. Periodic Fourier expansion gives P(ζ)=0 for every frequency ζ with nonzero coefficient.

Conversely, if Φ_n divides P, use the signed periodic word given by the coefficients of
    R(z)=∏_(p prime dividing n)(1−z^(n/p))   mod z^n−1.
Distinct subsets of the prime factors give distinct exponent sums modulo n: reduce their difference modulo p after dividing by n/rad(n), which forces the p-th coefficient to vanish. Thus each coefficient is 0,1 or−1. At an n-th root R vanishes exactly at the nonprimitive roots; it is nonzero at primitive roots. Hence its nonzero Fourier frequencies are all roots of P, giving a nonzero bounded recurrence solution of exact period n. The signed word is the difference of its positive and negative indicator bitstreams, which therefore collide. It may also be inserted into two nonperiodic bitstreams independently at the positions where the signed word is zero, when such positions exist.

Consequently the smallest possible ambiguity period is the least n with Φ_n|P. The product C(z) of the **distinct** cyclotomic factors annihilates every collision difference, so deg(C) consecutive original-bit marks always resolve any infinite ambiguity. The repeated multiplicity of a cyclotomic factor is irrelevant for bounded periodic differences; that explains why P=(1+z+z²)^2 has only the period-three zero-sum ambiguity, as in the 12321 example. For a finite length-d input-window state graph, a colliding pair that lasts at least 3^d transitions necessarily lies on such a periodic orbit, because the partial transitions on ternary states are injective.

## The exact 64→64 solution with only two consecutive decimal digits

Use Q=10206, with coefficients (6,0,2,0,1). Then
    c_i = 6b_i+2b_(i+2)+b_(i+4).
Its first digit reads one three-bit parity class, and the next reads the other. The subset sums of (6,2,1) are exactly {0,1,2,3,6,7,8,9}, all distinct. Hence two consecutive reads identify all 64 six-bit contexts with **no sidecar**. This is optimal since one decimal digit can have at most ten outcomes.

More generally for any r>=1 let Q_r=6+2·10^r+10^(2r). Then r consecutive decimal digits read exactly 3r bits, with disjoint stride-r triples, giving 8^r distinct reports. Subsequence consistency is a graph of eight vertices (the decoded triples) with the sixteen two-bit-overlap transitions along stride r; the named phase marks still matter to reconstruct the original number rather than a modular translate. In particular the hypothesis on π implies **every Q_rπ eventually omits digits 4 and 5** and its decoded triples agree at every stride-r overlap. A proof of infinitely many 4 or 5 at one such multiplier suffices. This is a concrete π-specific arithmetic target, not a proof that any such multiplier has the required digits.

There is an exact finite optimality classification among all five-digit carry-free Q with both endpoint coefficients positive and 3|Q. Their digit sums can be 3,6,9, giving 5+70+330=405 possibilities. Exactly 46 provide 64 different reports for two consecutive reads; all have sum9, and **10206 is the least Q**. Replay:
```js
let rows=[];
function rec(a,left){
 if(a.length===5){
  if(left||!a[0]||!a[4])return;
  let S=new Set;
  for(let b=0;b<64;b++){
   let x=0,y=0;for(let j=0;j<5;j++){x+=a[j]*(b>>j&1);y+=a[j]*(b>>(j+1)&1)}
   S.add(10*x+y);
  }
  rows.push([a.reduce((s,n,i)=>s+n*10**i,0),S.size]);return;
 }
 for(let i=0;i<=left;i++)rec([...a,i],left-i)
}
for(let sum of [3,6,9])rec([],sum);
let perfect=rows.filter(a=>a[1]===64);
if(rows.length!==405||perfect.length!==46||Math.min(...perfect.map(a=>a[0]))!==10206)throw Error("classification");
```

## Four carry-free decimal reads cannot hold thirteen independent bits

In fact the stride interleaving is optimal for up to four reads even if the nonnegative linear reads are arbitrary, rather than successive digits of one multiplier. For one row of integer weights with sum<=9, evaluate on independent fair bits. Its Shannon entropy is at most 13/4, and equality arises only from the multiset (1,1,2,5) or (1,2,2,4). Here is an exact check: for a partition of total<=9 into s positive weights, let c_t be the subset-sum multiplicities. For s<=3 the entropy is at most3. For s>=4 the bound is equivalent to the integer inequality
    ∏_(c_t>0)c_t^(c_t) >= 2^((4s−13)2^(s−2)).
```js
let eq=[];
function rec(left,min,a){
 if(!left){
  let s=a.length;if(s<=3)return;
  let d=[1];for(let w of a){let N=Array(d.length+w).fill(0);
    for(let i=0;i<d.length;i++){N[i]+=d[i];N[i+w]+=d[i]}d=N;}
  let p=1n;for(let c of d)if(c)p*=BigInt(c)**BigInt(c);
  let b=2n**(BigInt(4*s-13)*2n**BigInt(s-2));
  if(p<b)throw Error("entropy");if(p===b)eq.push(a.join(","));return;
 }
 for(let i=min;i<=left;i++)rec(left-i,i,[...a,i])
}
for(let n=1;n<=9;n++)rec(n,1,[]);
if(eq.sort().join(";")!=="1,1,2,5;1,2,2,4")throw Error("equality rows");
```
If m such rows injectively read n fair bits, then n≤Σ H(row)≤13m/4. For m=1,2,3 this gives n≤3m immediately. At m=4, n=13 would force all four rows to attain maximum entropy and the row outputs to be independent. With nonnegative coefficients, any shared bit gives strictly positive covariance, excluding independence. But disjoint four-bit supports use 16 named bits rather than 13. Thus n≤12. The explicit Q_r construction attains the four bounds 3,6,9,12. This precise constraint reflects the information content of decimal readouts, not a constraint on arbitrary nonlinear encodings.

## Archive routes

- [The 8×8 Sudoku/tiling marked seam](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/sudoku-64-columns-and-five-tilings-eight-by-eight-marked-seams.md): keep two three-bit addresses separately rather than pretending the seam operator is transposition. Here the two parity sublattices give the literal decimal address pair.
- [Cyclotomic split marked face complexes](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/absolute_cyclotomic_carry_split_face_complexes_20261210.md): factors are named surviving supports. Here squarefree cyclotomic support is the exact surviving ambiguity, while multiplicities disappear in the bounded orbit.
- [Pollock marked solid parity](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/pollock-dyadic-shell-density-and-marked-solid-parity.md): the three named coordinate bits, not their parity count, carry the precise solid register. The present stride-r read again separates three independent coordinates into one address, without conflating the geometric lattice with the decimal map.

The analytic problem is still to force one of these explicit forbidden digits or inconsistent overlaps in a genuine rational multiple of π arbitrarily far out. The carry observer itself is exact at every order.
