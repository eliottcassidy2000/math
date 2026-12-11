# Erdős #930 prime gaps: the Gumbel law beyond uniform CRT translates

Extend [Weil's prime-certificate Gumbel threshold](https://github.com/eliottcassidy2000/math/commit/7d0d42866b1a46238c147594df3a4e68f0e98cb0). Fix constants 1≤A<B. In the W-site window S+1,…,S+W, mark a site if a prime AW<p≤BW has valuation exactly one there. Let L_W be the largest unmarked run, including both boundary runs. Put q_p=(p−1)/p², λ=∑q_p and μ=Wλ, the sums over the probing primes.

**Theorem.** Choose S uniformly from *any* interval of X consecutive nonnegative integers. If log X / (log W)² tends to infinity, then
```
λ L_W − log μ  =>  Gumbel.
```
In particular this holds for starts S≤exp((log W)^(2+ε)) for each fixed ε>0, rather than requiring a complete prime-square CRT period with logarithm of order W. The leading length is still (log W)²/log(B/A). This is a random-start certificate, not a deterministic resolution of Erdős #930.

## A truncated CRT comparison for several test gaps

Let U be any set of O_r((log W)²) label sites, with fixed r. For each p, E_p is the event that p marks at least one site of U. Because p>W, these sites are mutually exclusive for that prime, giving probability |U|q_p under uniform residues mod p². For an intersection of j distinct primes, the exact CRT probability is the corresponding product. In any interval of X consecutive starts, its deviation from the CRT value is at most ∏p²/X: each residue class in that modulus appears with its expected frequency within 1/X, and the number of allowed residues is at most the modulus. This bound is independent of the interval's starting point.

Apply the upper and lower Bonferroni truncations through two consecutive orders near J=D_r log W. Under CRT the absolute truncation gap is at most
```
(|U| λ)^J / J! ≤ [exp(1)|U|λ/J]^J = O_r(W^(−r−2))
```
for a sufficiently large D_r (λ is of order 1/log W). The sum of errors in replacing all intersections through order J+1 is bounded by X⁻¹ exp(O_r((log W)²)), since there are O(W)^j choices and each modulus is at most (BW)^(2j). This is o(W^(−r−2)) by the range assumption. Hence avoidance of U agrees with the CRT value to error O_r(W^(−r−2)), uniformly in the eligible U. Requiring up to r additional sites to be marked costs just a 2^r inclusion-exclusion over whether each such site belongs to U, with the same error order.

## Count rare starts rather than compare the whole window

For fixed x, take ℓ=floor((log μ+x)/λ); then ℓ~(log W)²/log(B/A). Let Z count marked sites j≤W−ℓ followed immediately by ℓ unmarked sites. The rth factorial moment sums over ordered r-tuples of starts. Tuples with two sites at distance at most ℓ are incompatible. All others have rℓ disjoint forbidden sites and their number is W^r(1+o(1)). For each such tuple the previous comparison transfers its probability with error O_r(W^(−r−2)); multiplied by W^r this is negligible.

Under CRT, the probability of avoiding the rℓ forbidden sites is
```
prod_p (1−rℓq_p) = exp(−rℓλ+o(1)).
```
Indeed ℓ²∑q_p²=o(1). Conditionally on avoidance the prime experiment remains independent across primes, and each specified start has probability q_p/(1−rℓq_p) of being marked by that prime. If M_i counts primes marking the ith start, then E[∏M_i]=(1+o(1))λ^r: expand as a sum over distinct primes and note that exclusion of repeated prime indices costs a relative O_r(max q_p/λ)=o(1). Furthermore E[∏M_i]−Pr(all M_i≥1)≤∑_i E[(M_i)_2∏_{j≠i}M_j]=O_r(λ^(r+1)), again by expanding over distinct primes. Therefore the probability per compatible tuple is (1+o(1)) λ^r exp(−rℓλ). The factorial moments of Z converge to (e^(−x))^r for all fixed r, giving a Poisson limit of mean e^(−x) (the Poisson moment problem is determinate).

The only length-ℓ unmarked run that the count could miss is the initial boundary run, of probability O(μ⁻¹)+o(1) by the same avoidance bound. The terminal run is counted from its preceding mark unless it also includes the initial boundary. Consequently Pr(L_W<ℓ)→exp(−e^(−x)); the integer threshold choice changes the normalized location by only O(λ). For any fixed desired accuracy at a fixed x, Bonferroni on Z itself uses only finitely many of its factorial moments, so an interval length exp(C_x,accuracy (log W)²) already suffices for that accuracy for large W. The diverging ratio assumption gives the full limiting law without fixing an accuracy in advance.

Every selection of disjoint intervals containing a run of at least L_W+1 sites is certified simultaneously, because the witnessing prime divides just one site in the entire window and does so to valuation one. If that particular bank fails to certify a selection, its product need not be a perfect power. The proof uses only short intersections of the prime experiments, not independence of the entire translated window.
