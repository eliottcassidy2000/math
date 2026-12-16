# All higher moments of the terminal phase are moments of the rare jumps

Under RH, retain the setup of the [rare-jump law](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-affine-phase-rare-jump-law-under-rh.md): (Z=\log R+4), (\ell=\log X), and (a_2=\log3, a_4=\log5, a_s=\log((s+1)/(s-3))) for even (s\ge6). For every fixed real (q>1),
```
ell E[(-Z)_+^q] -> 2 sum_(s even >=2) a_s^q,
ell E[( Z)_+^q] -> 0.
```
For integer q≥2 the same therefore gives the signed limiting moments (and cumulants). The statement does not address the borderline first absolute moment.

Use the established finite cutoff (K=\lfloor\ell^2\rfloor), (Y_K=\sum_{s\le K}a_s\mathbf1_{L+s\ {m prime}}). The centered long piece (E=Z+Y_K) has (L^2) norm (O(\log\ell/\ell)), including its deterministic shift. It also has uniform size (O(\log\ell)). Indeed Brun–Titchmarsh bounds the harmonic sum beyond K: on a dyadic block of width H, the block contribution is (O(1/\log H)), and summing blocks between K and X is (O(\log\ell)). The more distant tail is (O(1/\ell)), and the crossing and pencil corrections are bounded. For (1<q\le2), monotonicity of probability-space norms gives (\ell\,E|E|^q=o(1)). For (q>2), the same follows from the uniform bound to power (q-2) times the second moment. Thus (E) does not affect the scaled (L^q) limit. The short-interval upper bound used for the (L^\infty) estimate is [Montgomery–Vaughan's Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708).

To control the many small near jumps without assuming independence, put (b_s=a_s\mathbf1_{L+s\ {m prime}}) and (B=\sum b_s). In the telescoping increment from adding (b_s), the difference between (B^q) and (\sum b_s^q) is bounded by
```
C_q (sum_(s<=K) a_s)^(q-r) · sum_(s<t<=K) [b_s^(r-1)b_t+b_t^(r-1)b_s],
where r=min(q,2).
```
That direct bound is sufficient for q≥2. For 1<q<2, improve it by adding jumps in *decreasing amplitude order*: if B_s is the previous sum, ((B_s+b_s)^q-B_s^q-b_s^q\le C_q b_s B_s^{q-1}\le C_q b_s\sum_{t<s}b_t^{q-1}). A more effective truncated argument now separates at a fixed M. The sum beyond M has expectation (O(\log K/\ell)) and second moment (O(1/(M\ell)+(\log K)^3/\ell^2)); naive interpolation of those two bounds leaves an unwanted log. Instead use decreasing cutoffs (M,2M,4M,\dots). In a dyadic block of size S, the weights are (O(1/S)). For 1<q≤2, if N primes hit the block then (N^q\le N+N(N-1)), so the block q-th moment is
```
O_q(S^(1-q)/ell + S^(2-q) log(2S)/ell²).
```
Use this only through (S\le\ell^{1/2}). The sum of the scaled (L^q) norms is bounded by (O_q(M^{-(q-1)/q})+o(1)). For the remaining blocks up to K, the entire tail has expectation (O(\log\ell/\ell)) and second moment (O(\ell^{-3/2}+(\log\ell)^3\ell^{-2})); interpolation there makes its scaled q-th moment (o(1)) for each q>1. The finite initial block has exactly the single-jump contributions in the limit, by the same two-prime upper sieve: the event of two fixed-offset hits has probability (o(1/\ell)). Let (M\to\infty). For q≥2 the direct pair bound above yields the same conclusion, since (\sum_{s\le K}a_s=O(\log K)) and the weighted two-hit error is (O_q((\log K)^{q+1}/\ell^2)).

Finally (x\mapsto x_+) is 1-Lipschitz, so the scaled norms of ((-Z)_+) and (Y_K) have the same limits, and the positive part of Z has zero limiting scaled norm. No prime-pair asymptotic enters.
