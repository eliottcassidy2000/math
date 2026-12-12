# A prime-matching obstruction to arbitrary fractional witnesses in Erdős #25

The [sharp transfer for complete coherent quotas](littlewood_erdos25_sharp_coherent_prime_packet_width_20261212.md) bounds the positive subset-witness bill by a vanishing function of Haar width. It cannot extend to arbitrary coherent banks merely by optimizing all nonnegative subset weights. **There are finite banks of distinct squarefree moduli and coherent residues whose Haar widths tend exponentially to zero, but whose optimized fractional witness bills are exactly 1.**

This is an arithmetic realization of the difference between probability thresholds and the [Kahn–Kalai expectation-threshold framework](https://arxiv.org/abs/math/0603218), not a counterexample to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). We do not infer a large activated integer count.

## The witness optimization and an exact prime-block transfer

For a bank ℱ of prime sets K, its positive witness bill is the minimum of
```
Σ_J w_J ∏_(p∈J) q_p
  subject to w_J≥0 and Σ_(J⊆K) w_J≥1 for every K∈ℱ,
```
where q_p=1/p. The empty witness is allowed, so the bill is at most 1. A witness inherits the coherent marks on its primes. If a row K is hit after its modulus clock, every subset witness has also passed its own clock. Counting as before gives A(X)≤X times this bill for every cutoff, so it is a natural positive-only strengthening of the complete-quota method. The costs are expectations of positive monomials; the LP does not allow signed inclusion–exclusion.

Let a logical bank be any family ℰ of subsets of an edge-address set E. For each address e, give it a finite disjoint block of primes P_e. Expand a logical row F into all prime rows obtained by choosing one prime from each P_e with e∈F. Define
```
λ_e = Σ_(p∈P_e) q_p,       u_e = 1−∏_(p∈P_e)(1−q_p).
```
Two distinct laws are preserved exactly:

- The physical Haar width is the probability that the random logical set contains a row, with edges independently present at rate u_e. An edge is present when at least one prime in its block hits the mark.
- The optimized physical witness bill equals the optimized logical witness bill at product **weights λ_e**. A logical weight on witness G expands to every choice of one prime per e∈G, with total cost ∏λ_e. Conversely discard physical witnesses not contained in any expanded row. Average their row constraints by choosing a prime in block e with probability q_p/λ_e, independently across e. For each logical witness G, collect the averaged weights of the prime witnesses over G. The logical constraints follow from averaging, and multiplying the averaged witness weight by ∏λ_e gives exactly its former total physical cost. This proves equality without requiring λ_e=u_e.

## Perfect matchings keep the positive bill at 1

Take E to be the edges of K_(n,n), n≥3, and ℰ to be its perfect matchings. Use only primes p>n³. In each of the n² blocks, accumulate unused prime reciprocals to a first total λ_e≥3/n. The divergence of prime reciprocals makes every finite block possible, with 3/n≤λ_e<3/n+n^(−3). The expanded rows use distinct primes, have exactly n factors, and specify distinct squarefree moduli. Choose arbitrary coherent marks, for example all zero.

For any j-edge partial matching G, a uniformly random perfect matching contains G with probability 1/(n)_j. A set of inconsistent edges has probability zero. Since the geometric mean of the largest j terms of n,n−1,…,1 is at least the geometric mean of all n, and n!≥(n/e)^n,
```
P(G is contained in the random matching) ≤ (e/n)^j ≤ ∏_(e∈G) λ_e.
```
The same inequality holds for the empty witness. Average the covering constraints against the uniform perfect matching. The cost of every feasible logical witness bank is at least 1, so both logical and physical bills equal 1. This witnesses the obstruction even when fractional weights can be placed on every subset and rank simultaneously.

Yet a left vertex has no active incident edge exactly when all primes in its incident blocks miss. These left-isolation events are independent because distinct left vertices use disjoint blocks. The mass of one such event is at least exp(−4): log(1−q_p)≥−q_p/(1−n^(−3)), and the incident reciprocal mass is less than 3+n^(−2). A perfect matching excludes every left-isolation event. Therefore the Haar width is at most
```
(1−exp(−4))^n ≤ exp(−n exp(−4)).
```
The width goes to zero even though the witness cost never drops below one. One can also choose all prime blocks disjoint across a sequence of n's. No issue about repeated moduli or overlapping congruence coordinates causes the obstruction.

**What must change.** A proof via witnesses for arbitrary coherent rows needs something outside the positive lower-order monomials in this LP: signed cancellation, absent-edge certificates, or a way to exploit the actual order of the integer cutoff. Here the necessary no-isolated-left screen has a product of factors "at least one prime hits", each of which is immediately small using its complement. Positive witness averaging is blind to that screen. With zero residues this example belongs to the classical multiples setting, so failure of this proof template is not failure of logarithmic density.

## Exact finite checks

The replay checks (n)_j(3/n)^j≥1 in integer arithmetic for all n=3,…,300 and 0<j≤n. The small weighted graph census is only a check of the logical matching encoder, not a substitute for the asymptotic prime-block argument.

```js
let spreadChecks=0;
for(let n=3;n<=300;n++){
 let falling=1n, three=1n,power=1n;
 for(let j=1;j<=n;j++){
  falling*=BigInt(n-j+1);three*=3n;power*=BigInt(n);
  if(falling*three<power)throw Error("spread");
  spreadChecks++;
 }
}
function hasMatching(g,n,left=0,used=0){
 if(left===n)return true;
 for(let j=0;j<n;j++)if(!(used>>j&1)&&(g>>(left*n+j)&1)&&hasMatching(g,n,left+1,used|(1<<j)))return true;
 return false;
}
let num=0n;
for(let g=0;g<1<<16;g++)if(hasMatching(g,4)){
 let w=0;for(let x=g;x;x&=x-1)w++;
 num+=3n**BigInt(w);
}
console.log({spreadChecks,weightedMatchingN4:[String(num),String(4n**16n)]});
```
