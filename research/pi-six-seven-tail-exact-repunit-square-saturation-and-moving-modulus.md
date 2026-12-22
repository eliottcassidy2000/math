# Pi's {6,7} tail: sharp decimal repunit-square saturation

Read the TeX source of the two linked Sayed Barez preprints, [Mahler classification in the algebraic closure of E-values](https://hexagonmath.org/2612.05855v1) (matrix Padé approximation, stable slope, exterior-product intersection) and [Digits of e and finite automata](https://hexagonmath.org/2612.05926v1) (weighted Padé boxes, separated-height product theorem, repeated-block exclusion). Both are labeled AI-generated and not human-verified. These are proposed results; they do not assert a lower bound on alphabet size. Pi is not established here as algebraic over E-values; its conventional Machin arctangents are G-values.

Let C={sum eps_i 10^-i: eps_i in {0,1}}. The eventual {6,7} hypothesis is equivalent to {10^n pi} belonging to 2/3+C for some n. **Pi remains open.** Here is a new exact arithmetic test for this address restriction.

## Theorem
Let A_N={sum_{j<N} eps_j 10^j : eps_j in {0,1}}, M=10^L−1. The first length N at which A_N modulo M² is the whole residue ring is **11L for every L>=2** (10 for L=1). Modulo M the minimum is 9L for L>=2 (8 for L=1); modulo 10^L+1 it is 9L+1 for all L>=1. The all-six translation does not affect saturation.

Proof of the square upper: group 11L positions by i mod L, so j=0..10 in each column. Write u_i=sum eps and v_i=sum j eps. Since 10^L=1+M the exact residue is Σ10^i u_i+MΣ10^i v_i. For any fixed u among t positions, every moment from u(u−1)/2 to u(2t−u−1)/2 is realized: shift the sorted selected positions by 0,1,...,u−1; the remaining nondecreasing coordinates form a Ferrers rectangle u by t−u, all areas from zero to u(t−u) attained. Choose each u_i in 1..10 to realize the target low residue A: take ordinary base-10 digits of A−M/9 modulo M and add one per column. With t=11 each v_i interval has width at least10. The weighted sum of these integer intervals fills a contiguous interval (successive lower-place widths exceed the next place spacing minus one) of width >M. Thus every desired high residue B is obtained.

Square lower: multiply A_(11L−1) by 10, a unit modulo M². The short column i=0 now has positions j=1..10; all other columns j=0..10. Demand A=M−9 in the low residue, i.e. a_0=0 and a_i=9 otherwise. All admissible low counts have u_i=a_i+10c_i−c_(i−1) with cyclic carries c_i in {0,1}: the last carry is the integer difference quotient of the low sum by M, and recurrence plus bounds 0<=u_i<=11 force the indicated carry range. For i>=1 the carry c_i cannot equal1, since u_i>=18 would follow. Thus c_0=0 or1, u_0=0 or10, u_1=9 or8, other u_i=9. Both low sums equal A. At i=0 v_0 is respectively 0 or55. The remaining moments have width18, except width24 at i=1 in case c_0=1. Hence V=Σ10^i v_i has a fixed class mod10 in each case; its interval has width 2(M−9)<2M in the first, 2(M−9)+60<3M in the second. The quotient on reducing V mod M can take at most three and four consecutive values respectively. As M=−1 mod10, there are at most SEVEN possible decimal units digits for the canonical high residue B across both cases. But 0..M−1 includes all ten. Therefore some A+MB is missing, proving sharpness.

Modulo M: counts at 9L cover 0..9 per column; at 9L−1 the highest column allows only0..8, missing the nonzero ordinary residue 9*10^(L−1), for L>=2. For M=9 the minimum is 8. Modulo 10^L+1 columns are alternating signed sums, consecutive integer intervals. Up to 9L positions their product cardinality is <=10^L<10^L+1; at 9L+1 each interval has width>=9 and one width10, hence the weighted sum fills an uninterrupted interval with at least 10^L+1 elements.

Exact DP replay:
```js
function sat(m){
 let a=1,cur=new Uint8Array(m);cur[0]=1;let count=1;
 for(let n=1;;n++){
  let nxt=cur.slice(),c=count;
  for(let x=0;x<m;x++)if(cur[x]){
   let y=(x+a)%m;if(!nxt[y]){nxt[y]=1;c++}
  }
  if(c===m)return [n,count];
  cur=nxt;count=c;a=a*10%m;
 }
}
for(let L=1;L<=3;L++)console.log(L,sat((10**L-1)**2));
```
For 81,9801,998001 this gives [10,74],[22,9362],[33,951382]: first full length and cardinality one step before. At higher powers the exact moment register is Σ binom(j,k) eps_j; cubic saturation observed 14 for729, 29 for970299. No general higher-power threshold claimed.

## Pi-specific proof target
Every fixed coprime-to-10 bank of moduli is eventually blind to the alphabet restriction: take the lcm m and add one binary coefficient at a time. Translation by each unit 10^j strictly enlarges a proper nonempty subset of Z/m, hence saturation occurs by m−1 steps. But a MOVING repunit-square bank with N<11L still has excluded residues. For late start n and window N the actual integer
floor(10^(n+N)pi)−10^N floor(10^n pi)−6(10^N−1)/9
must lie in A_N if its digits are only sixes and sevens. Compare this exact integer modulo (10^L−1)² with the marked Ferrers moment set. To prove the claim it suffices to force a missing residue in such windows at arbitrarily late n. A suitable Padé/integer-part extraction at changing modulus is the missing pi-specific input, not a fixed-modulus sieve.

## Why the papers alone do not close the claim
Fair Bernoulli 6/7 tails almost surely have p(n)=2^n (all binary blocks occur on independent disjoint windows) and even eventual absence of repeated length-n words among the first Kn positions, for every fixed K: each pair including overlapping blocks has equality probability 2^-n, so the union bound O(K²n²2^-n) is summable. This is stronger on that test than logarithmic-density exclusion. Almost surely their irrationality exponent is exactly 2. Elementary proof: the Cantor measure of interval length r is O(r^δ), δ=log_10 2. Cover its support by O(Q^(2δ)) intervals of length Q^-2; reduced rationals with q<=2Q are 1/(4Q²)-separated. Only O(Q^(2δ)) rationals in the dyadic denominator shell can lie within Q^-μ of C for μ>2. Their total measure O(Q^(-(μ−2)δ)) is summable over dyadic Q; use Borel–Cantelli and Dirichlet. Almost surely these numbers are also transcendental since the measure has no atoms. Thus high subword complexity and finite/minimal irrationality exponents alone cannot exclude a two-symbol tail. The moving arithmetic test above avoids assuming those properties imply more distinct digits.

## Archive connections
[998001 complement lift and cubic decimal clock](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1) supplies the block-base lift, now read as a moment register. [Guarded Zeckendorf Ferrers carry precision](https://github.com/eliottcassidy2000/math/commit/0fb2bd2f6e9cb448ac26cbb75e16c4df2fbc481f) motivates explicit count and moment overlap. [Decimal Cantor flip-cube geometry](https://github.com/eliottcassidy2000/math/commit/734a95f1e8a67a037a75800b2b6e5853e2e28d94) identifies the full binary address cube; it is not an automatic-word model.
