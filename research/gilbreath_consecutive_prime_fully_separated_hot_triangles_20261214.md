# Infinitely many entire Gilbreath triangles with all heights far apart

2026-12-14. **For every positive N and L, infinitely many blocks of N+1 consecutive actual primes have the following property. Their half-gap absolute-difference triangle, including the N top gaps and the apex, consists of positive integers and every two cells differ by at least L. In fact there is one modulus Q for which the residues of all the cells, together with zero, have circular spacing at least L.** One may require all input primes to agree in any specified reduced class modulo 2m for an odd squarefree m, in which case the same spacing holds after dividing the half-gaps and all their descendants by m. This is exterior to the prime-3 wall; it is not a counterexample to or a proof of the conjecture.

This differs from [Kaczynski's unbounded hot boundary ribs](https://github.com/eliottcassidy2000/math/blob/31c59ed25a856f91df5d54f5410f571f0104bf69/research/gilbreath_growing_hot_ribs_prime_barrier_20261214.md). There the height and depth may grow as a function of X with a quantitative local count. Here the parameters are fixed before invoking a theorem, but **all** interior cells, not just two named boundaries, are positive, high and separated.

## 1. Give a sieve the freedom to delete labels but never repeat one

In [Cheuk Fung Lau, Residue Class Patterns of Consecutive Primes, Definition 1.4 and Theorem 1.5](https://arxiv.org/html/2409.12819v2#S1), take r=2 and the requested word length N+1. It gives a fixed M. For any M prescribed reduced classes of a squarefree modulus, infinitely many consecutive-prime strings of length N+1 realize some order-preserving selection, with at most one index from each prescribed block since r=2. Thus select distinct labels, not necessarily adjacent labels. No assertion of arbitrary fixed ordered tuples is needed.

Set C=2^(N+1), B=C+2, and take a prime Q larger than 4mLCB^M and coprime to 2m. Prescribe the jth class to be 1+2mLB^(j−1) modulo Q, and the same requested reduced class modulo 2m, on the squarefree modulus 2mQ. Every Q-component lies strictly between 0 and Q, so the classes are indeed reduced and pairwise different. The selected prime block has distinct indices j_0<...<j_N. For normalized half-gap tape g_i=(p_(i+1)−p_i)/(2m), one has

    g_i ≡ L(B^(j_(i+1)−1) − B^(j_i−1)) mod Q.

## 2. Retain the support that is common to every fold orientation

In an actual cell (t,x) of the absolute-difference triangle, carry its actual fold signs. That cell is an integer combination of g_x,...,g_(x+t) with coefficient l1 norm at most 2^t; this follows from the two-parent subtraction rule. Written in the prime-position labels, its coefficient l1 norm is at most 2^(t+1). Modulo 2 the signs disappear, and if we identify positions with monomials in Z, the prime-position coefficient vector is exactly the coefficient vector of

    Z^x(1+Z)^(t+1) in F_2[Z].

The initial gap contributes 1+Z at its two endpoint positions, and each row multiplies by 1+Z. These polynomials are nonzero and pairwise different: their multiplicities at Z=0 and Z=1 recover x and t+1. So subtracting any two different cells, or one cell and zero, produces a nonzero integer coefficient vector on the **distinct selected labels**, with l1 norm at most C. The vector need not be known to the decoder; its binary support is enough to prove separation.

A nonzero such coefficient vector cannot evaluate to zero at (B^(j_i−1))_i: its largest occupied exponent gives a leading term bigger than all lower terms combined, because B−1>C. Its value in absolute magnitude is at most CB^(M−1). Therefore every pair-difference has residue represented by a nonzero multiple of L of magnitude below Q/2. This proves the claimed circular and integer spacing. Neither a randomized model nor a prime-tuples conjecture is used.

## 3. Consequence for a path inside the triangle

Any backward path of d steps contained in such a triangle has d different skipped sibling cells, all positive and pairwise L-separated. The total price is at least L d(d+1)/2. Along the actual larger-parent path, this is exactly a lower bound for the deficit from the final chosen ancestor to the starting height. This is an explicit **quadratic** local price, independent of which orientation choices get used. It does not by itself put the prime-3 wall or the candidate origin inside the certified triangle.

[Weil's two-rib uncertainty theorem](https://github.com/eliottcassidy2000/math/blob/0a6b40a1c7bbc51b9b858aa84c7f7b299a4cc095/research/weil_gilbreath_pascal_rib_pareto_by_top_support_degree_20261214.md) uses a binary coefficient witness and keeps its individual marked address. The additional move is to push a simultaneous prime-position coefficient dictionary through a sieve that only promises an injective subsequence. For a later wall test one would need a positional or density theorem for such packets, not just their existence.

Archive draws: [Fibonacci vs. Frobenius](https://github.com/eliottcassidy2000/math/commit/d2b3e3c8) distinguishes clocks sharing a residue view; here we choose the residues specifically to preserve what the clocks might otherwise share. [The five-target Pollock moment wash](https://github.com/eliottcassidy2000/math/commit/7c444ff5930e3c9bcd0b24305044dce03762efa7) separates the rigid coefficients from their constants; subtraction here removes the common CRT phase. [The affine Kummer row test](https://github.com/eliottcassidy2000/math/commit/fca54a6d1ad3ea03dc0c43644703c95fe1cc6ad4) tests all translates on the same marked packet; we require a single modulus to work after every possible injective subselection.

## Fixed-scale abundance from the positive sieve mass

For any fixed N,L,m and fixed requested phase, and every eta>0, every sufficiently large [X,3X] admits at least X^(1−eta) pairwise disjoint prime-rank blocks of the asserted type. For this refinement we use [the proof of Lau's Proposition 5.6 and Theorem 1.5](https://arxiv.org/html/2409.12819v2#S7), not just the infinite-occurrence conclusion. Keep the sieve arity k, squarefree arithmetic modulus q=2mQ, and test functions fixed, and denote the large sieve variable by U to distinguish it from the triangle size N. Before the existence step Lau lower-bounds the weighted score by c (U/W) B_sieve^(−k) with c>0 by taking the weights' cutoff parameters as in Proposition 5.6. The O(delta) and the strict gap in his proof permit fixed choices with a positive margin uniform in U. Chebyshev gives W≤U^(2 epsilon) for the pre-sieving cutoff epsilon log U; B_sieve≤log U. Choose epsilon sufficiently small in the proposition, with 2 epsilon<eta/3.

In a positive-score summand the unweighted score is at most k, and the squared sieve weight is U^o(1) uniformly: the coefficient bound lambda=O(1) in Section 5 gives w_n≪product_i tau(qn+h_i)^2=U^o(1) for fixed k. Discard nonpositive terms and divide the lower bound by the per-term upper bound. This gives at least U^(1−eta/2) successful sieve translates for large U (shrinking epsilon further if needed). Each yields a qualified consecutive-prime block in [qU,2qU+o(U)], by the Erdős–Rankin exclusion in the proof of Theorem 1.5. A fixed starting prime can arise from at most k translates, since it must equal qn+h_i. Each distinct starting rank overlaps at most 2N other distinct starting ranks, so greedy deletion retains a fixed positive fraction with disjoint rank intervals. Taking U=ceil(X/q) and absorbing the constants by the exponent slack proves the bound.

This is still a bulk statement for fixed parameters with potentially enormous thresholds. It is not a short-interval estimate uniform in the packet size, coverage of the wall, or a proof of Gilbreath's conjecture.

## Exact finite algebra replay

20,520 synthetic triangle cells under different subselections and nonnegative lifts. This probes the separation argument only; the prime existence is Lau's theorem.

```js
function audit(n,inject,seed){
 const B=(1n<<BigInt(n+1))+2n,L=17n,Q=(1n<<BigInt(n+3))*L*B**BigInt(inject.at(-1)+1)+1n;
 const labels=inject.map(i=>L*B**BigInt(i));
 const g=labels.slice(1).map((v,j)=>v-labels[j]+BigInt((seed*(j+1)+j*j+7)%19)*Q);
 let a=g,seen=new Set([0n]),count=0;
 while(a.length){
  for(const x of a){
   const r=x%Q;
   for(const y of seen){const d=(r+Q-y)%Q;if(d<L||Q-d<L)throw Error("packing");}
   seen.add(r);count++;
  }
  a=a.slice(1).map((v,j)=>v>a[j]?v-a[j]:a[j]-v);
 } return count;
}
let total=0;for(let n=1;n<=18;n++)for(let s=0;s<18;s++){
 let j=0;const inject=Array.from({length:n+1},(_,i)=>(j+=1+((s*i+i*i)%4)));total+=audit(n,inject,s);
}console.log(total);
```
