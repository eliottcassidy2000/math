# A Gaussian factor in the conjugates of MRB partial sums

Write S_N=Σ_(n≤N)(−1)^n(n^(1/n)−1), and choose an embedding of Q(S_N) uniformly. Center the resulting conjugate by its expectation and divide by √N to obtain Z_N. **Every subsequential weak limit of Z_N is a convolution of a circular complex Gaussian of variance log 2 with another probability law.** Variance here means E|G|², so each real coordinate of that Gaussian has variance (log 2)/2. The residual sequence is tight and its limiting laws have second moment at most 1−log 2. No full limit law or irrationality of MRB is claimed.

In particular, uniformly in the center of a complex disk of fixed radius r,

    limsup_(N→∞) sup_z Pr(|Z_N−z|≤r) ≤ 1−exp(−r²/log 2).

The statement counts every conjugate exactly once, by the primitive-element theorem in the [exact MRB field note](mrb_exact_partial_sum_degree_20261210.md).

## Actual embeddings are independent character coordinates

The exact field proof gives the compositum of prime radicals p^(1/M_p), and its degree is exactly ∏_p M_p. An embedding picks an image p^(1/M_p) exp(2πiB_p/M_p) for every p. It is uniquely determined by those choices; the number of embeddings equals the product of the numbers of choices. Therefore all tuples occur, and uniform embeddings give exactly independent uniform B_p mod M_p. Equivalently the phases on finite products are uniform characters of the finite exponent group from the field note. This uses the actual embeddings, not a model of independently changing each summand.

Split those independent coordinates into their primary denominator parts by CRT. Fix Q=√N log N, for N sufficiently large. For a prime q>Q no n≤N has q²|n, and no n has two such factors. Thus exactly the indices n=qk, 1≤k≤N/q, depend on the primary q characters. Given all denominator coordinates at primes ≤Q, write their normalized sum as a sum of independent blocks X_q, q>Q. Terms of n with no prime factor >Q give a residual Y_N, measurable in the conditioned coordinates.

For n=qk the q-primary frequency in the rational-prime **q coordinate** is the inverse of k mod q (as an element of order q, up to the common identification with F_q). It is always nonzero. Two different k give different values, since k<q. No two such frequencies, including a repeated k, add to zero: that would require k+l≡0 mod q, whereas 0<k+l≤2N/q<q. The expectation, Hermitian cross terms and all holomorphic second moments in a block therefore vanish except for the diagonal Hermitian squares. This is exact, even conditioned on all lower coordinates.

Thus the conditional real covariance matrix of X_q is half its deterministic variance times the identity, where

    V_q = (1/N) Σ_(1≤k≤N/q) (qk)^(2/(qk)).

Also |X_q|≤2√N/q uniformly, since n^(1/n)≤2. In particular max |X_q|=O(1/log N). The total variance is

    Σ_(q>Q) V_q = Σ_(Q<q≤N) 1/q + o(1) → log 2.

The first equality uses uniform convergence of n^(2/n) to one for n>Q and an O(π(N)/N) floor error. The limit uses the usual reciprocal-prime Mertens formula and log Q=(1/2+o(1))log N.

## Conditional Gaussian convergence and the residual

For any fixed h∈R², expand the conditional characteristic function of X_q to second order. Its quadratic term is −|h|²V_q/4. The absolute sum of the cubic errors is bounded by a constant depending on h times (max |X_q|)Σ V_q, which tends to zero. The sum of squared quadratic terms also vanishes, because max V_q tends to zero. Hence the product of the conditional characteristic functions converges, uniformly in the conditioned coordinates, to exp(−|h|² log 2/4). This proves asymptotic independence of the Gaussian factor from **any** low-coordinate statistic in this argument, not just weak convergence of the high-prime sum by itself. In particular

    E exp(i⟨h,Z_N⟩)
      = exp(−|h|² log 2/4) E exp(i⟨h,Y_N⟩) + o(1),

where Y_N includes the centering of the low-coordinate sum.

Distinct radical exponent vectors are pairwise orthogonal under the uniform embedding character measure. The lone duplicate at n=2,4 and the deterministic n=1 contribute O(1/N) to the normalized variance. Thus E|Z_N|²→1; subtracting the high-prime conditional variance gives E|Y_N|²→1−log 2. Both sequences are tight. Along any weakly convergent subsequence of Z_N, take a further subsequence on which Y_N converges, and use the characteristic functions above. The limiting law is the required convolution. The residual moment bound follows by lower semicontinuity.

For any probability law μ, the convolution G*μ gives no disk of radius r more mass than G gives the disk at zero. For G, this maximality follows by integrating its concentric disk superlevel sets: the area of their intersection with a disk is maximal when their centers coincide. The radial Gaussian integral is 1−exp(−r²/log 2). To get the uniform limsup, take a subsequence with near-maximizing centers. If the centers escape, tightness makes the disk masses tend to zero. Otherwise pass to a convergent subsequence of centers and a weak limit of laws; the disk bound follows by enlarging r slightly, using the closed-set Portmanteau inequality, then shrinking the enlargement.

The positive-real embedding itself tends to the MRB constant without the √N scaling, so this describes the spread of the other embeddings rather than providing rational approximants to that particular limit.

## Arithmetic sanity check and archive controls

The replay counts marked private prime groups, checks absence of inverse collisions in every group, and verifies the contribution to normalized variance in finite examples. The convergence is proved above, not inferred from these values.

~~~js
for(const N of [1000,10000,100000,1000000]){
  const Q=Math.sqrt(N)*Math.log(N);
  const composite=new Uint8Array(N+1);
  for(let p=2;p*p<=N;p++)if(!composite[p])
    for(let k=p*p;k<=N;k+=p)composite[k]=1;
  const seen=new Uint8Array(N+1);
  let count=0,variance=0;
  for(let q=Math.floor(Q)+1;q<=N;q++)if(!composite[q]){
    const K=Math.floor(N/q);
    if(!(2*K<q))throw Error("inverse-pair cutoff");
    // Inversion is a bijection of the nonzero field; k+l<q rules out negatives.
    for(let k=1;k<=K;k++){
      if(seen[q*k]++)throw Error("index in two prime blocks");
      count++; variance+=(q*k)**(2/(q*k))/N;
    }
  }
  console.log(N,count,variance);
}
~~~

- [March partial Fourier coherence](https://github.com/eliottcassidy2000/math/commit/bdf45dc09eedeaa8f2a009e5e1b86194b87f585e) separates a marked pairwise overlap from a whole-code assertion. Here exact Hermitian and holomorphic two-moment tests make each block isotropic, but do not by themselves establish the full MRB law.
- [May tournament self-flip census](https://github.com/eliottcassidy2000/math/commit/956cc30d71e7eb15e010a782a40e3a45ee571ffe) first separates orbit types before a projected count. Here a term's largest denominator prime identifies a block only beyond the square-root threshold.
- [March Petersen fractional coloring](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17) distinguishes a fractional statistic from an integral invariant. Here log 2 is a variance fraction, not a claim about the entire arithmetic law.
