# Verdict-only raw determinant reports with unequal jump sizes

The [mod-192 verdict-only Newton projection](https://github.com/eliottcassidy2000/math/blob/5c0d955ed9d43d5465cd03d1f32d973f8f46e2ed/research/nemenyi_gilbreath_mod192_verdict_only_newton_reads.md) uses the same downward jump at its four necessary cuts. The entire raw-modulus versus positive-copy rank frontier has an exact prime-local description even when the jumps differ.

Suppose a line of placements has b≥2 verdict-changing cuts. At each marked cut i in order, only its own raw input changes, down by M_i>0. Other input jumps may happen inside verdict bands but each adjacent placement still changes only its own label. Allow fixed translations and positive integer copies of chosen raw slopes; publish only the determinant slope sum modulo n, up to additive public normalization. Require exactly two possible residues, one for each verdict. Rank below counts raw-slope slots, not raw arithmetic size or resistance to faults.

For each prime p let a_i=v_p(M_i), A=max_i a_i, m_i=M_i/p^{a_i}, and let [z]_p be the representative in {1,…,p−1} for a nonzero residue z. The point to compare at p is
```
 n_p = p^(A+1)
 R_p = min_(1≤c<p) Σ_i p^(A−a_i) [(-1)^(i−1) c/m_i]_p .
```
The Pareto frontier consists **exactly** of the nondominated points (n_p,R_p). In particular a composite modulus never improves either resource over all the prime-power choices, even when jumps have different valuations. The finite search may take all primes p≤(max_i M_i)R_2; primes beyond this bound either cannot beat R_2 or are dominated.

## Proof

Number the successive changes relative to the first verdict band. The difference size must be a common nonzero residue u modulo n, with alternating signs. Taking the global negative if needed, the congruences are M_i w_i ≡ (-1)^(i−1)u modulo n, with positive copy counts w_i. Each interior jump must be zero modulo n and can be discarded. These conditions are sufficient by taking prefix sums.

Project a feasible n onto a prime power p^a dividing n on which u stays nonzero. Write ν=v_p(u)<a. Every congruence forces a_i≤ν and v_p(w_i)=ν−a_i. Let δ=ν−A. All weights are divisible by p^δ, so divide the weights and u by p^δ and reduce the divided congruences modulo p^(A+1). This yields an observer with no greater modulus and no greater rank. Its new difference is p^A c for some nonzero c modulo p. The least positive weight at each boundary is precisely the summand in R_p, by dividing the local congruence by p^{a_i} and inverting m_i modulo p. Since c is the only shared choice, minimizing over c is exact.

For finiteness, (max_i M_i)R_2≥2^{A_2+1}=n_2, since some jump is at least 2^{A_2} and R_2≥2. Any p above that search bound has n_p>n_2, so a competitive point would have rank≤R_2. But the positive sum M_1 w_1+M_2 w_2 is a nonzero multiple of p and at most (max_i M_i)R_2, a contradiction.

## Checks and transfer

For b=2k equal jumps M, each pair of signed representatives sums to p, giving R_p=kp and n_p=p^(v_p(M)+1). The Pareto points are the strict record lows of n_p as p increases through the primes. This reproduces (5,10),(9,6),(128,4) when M=192 and k=2. For jumps (192,128,192,128), the p=2 bank needs (2,1,2,1) copies modulo 256. By contrast p=5 needs only one copy per cut: the four jump residues modulo 5 are 2,−2,2,−2. The different jumps can make the smallest modulus also the lowest-rank observer.

Positive copies and translations still cannot hide several verdict-equivalent bands if the **whole** Newton polygon is published: its total slope strictly decreases at each visible boundary. The field reduction works only because the raw total is projected before publication. This is an exact finite observer statement, not cryptographic privacy or a prime-gap bound.
