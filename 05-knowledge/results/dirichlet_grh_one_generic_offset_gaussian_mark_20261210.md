# One generic fixed offset suffices for the Gaussian GRH observation

December 10, 2026. [Shannon's arbitrarily slow Gaussian grid](https://github.com/eliottcassidy2000/math/commit/dd3f64b37718690e6fb054e6aa0003ef14b1163a) produces a large sample at at least one of M+1 sites in a fixed log interval. The low exponential modes cannot spend much of that interval below the same exponent. Combining the grid witness with [Nazarov's measurable-set Turán inequality](https://www.mathnet.ru/php/archive.phtml?jrnid=aa&option_lang=eng&paperid=397&wshow=paper) gives **one offset, chosen once**: almost every offset works at all sufficiently large centers, for each fixed off-line growth tolerance, and simultaneously for all primitive Dirichlet characters. This is a generic or randomized mark, not a certified prescribed deterministic site.

Use the same centers T=j log 2 and any schedule M→∞ with M≤T^(1/3), Gaussian variance b=T/M, and prime cutoff Y=exp(T+O(T/√M)) with the constants of Shannon's construction. Let F_{χ,j}(v) be the normalized prime-only reading at log time T+v with v in [0,log 2]. At a fixed conductor it can be obtained by one vector of certified rational residue sums, then projected to exact conductor as in [Euler's rational contrast construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796892142566069).

If a_* = sup(Re ρ−1/2)>0 for χ, then for almost every v the same mark has
    lim_(j→∞) (1/T) log |F_{χ,j}(v)|² = 2a_*.
On GRH it is uniformly ≤exp(o(T)) on the entire offset interval. The good set of v can be made common to all primitive characters by taking a countable intersection. Thus one random offset drawn once suffices almost surely for the corresponding observation-count test, and a fresh independent draw per center is not needed.

## Proof: measure the anti-concentration instead of choosing a node

The Gaussian decomposition in Shannon's note gives on the offset interval a low-mode exponential polynomial
    P_j(v)=Σ_(|Im ρ|≤20√M) c_(ρ,j) exp((ρ−1/2)v)
with N_j≪_χ√M log(2+M) distinct frequencies, and an error uniformly exp(o(T)) for the prime-only stream (exterior modes, certified cutoff and rounding, and the prime powers). The normalized real parts of every exponent have absolute value at most 1/2. The grid annihilator from that same proof gives ||P_j||_∞ ≥ exp((a_*−ε/4)T) for every fixed ε in (0,a_*) and all large j: fix a zero within ε/8 of the edge and absorb its e^o(T) coefficient loss.

Let E_j be the set of offsets with |F_{χ,j}|≤exp((a_*−ε)T). For large j the error is negligible at that threshold, so sup_(E_j)|P_j|≤2exp((a_*−ε)T). Nazarov's inequality on a fixed interval bounds the full supremum by the restricted supremum times e^O(1)(C/|E_j|)^(N_j−1). Therefore
    |E_j| ≪ exp(−c ε T/N_j)
          ≪ exp(−c_(χ,ε) T^(5/6)/log(2+T)).
For a single frequency the same conclusion is immediate from its bounded real exponent. This bound is summable along T=j log 2. Borel–Cantelli, which requires no independence between the E_j, shows any fixed random offset falls in only finitely many bad sets. Take a countable sequence of ε values tending to zero and use the full-window upper bound from the Gaussian decomposition. This proves the asserted limit. The statement for a fixed conductor family follows by the finite primitive character projection.

The mark admits exact rational approximation even if the generic v itself is not rational: round v within e^(−2T) on a rational mesh before evaluating the certified prime summands. For the retained modes the derivative is at most O(√M)exp(a_* T+o(T)), so rounding is exponentially negligible; the other terms are already subexponential. This assumes access to the chosen offset to the stated accuracy, not an explicit computability claim for every generic real. One can instead choose a finite uniform mesh independently at each j: the polynomial energy proof or a union bound for tiny mesh intervals gives the same summability via its derivative and a slightly relaxed threshold. These results concern a reduction in required observations. The wider prime pass remains, and no arithmetic upper bound proving GRH is claimed.
