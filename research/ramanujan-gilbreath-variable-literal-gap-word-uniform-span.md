# Uniform prime-span tax even when the reference gap word changes

Let r≥2 be fixed. In a block of L consecutive prime gaps with full span S, suppose some one literal word of r−1 positive full gaps occurs at least δL times, for fixed δ>0. The word may depend arbitrarily on the block. Uniformly in the word and in the starting prime,
$
S/L \gg_{r,\delta} (\log L)^r/(1+\log\log\log L)^{r-1}
$
for sufficiently large L. In particular, a positive proportion of all gaps equal to any one gap, even a varying gap, costs mean span at least order log² L / (1+log log log L). This extends the [fixed-word interval result](https://github.com/eliottcassidy2000/math/blob/aa910d193e0908911111bcde3ad97c72b7a0d685/research/gilbreath-literal-gap-edit-selberg-logarithmic-span-bounds.md). It uses actual prime constellations; it does not control parity-only matches or establish Gilbreath.

## The two height regimes

Write h for the full length of the word. Each gap in the block belongs to at most r−1 matching occurrences, so S≥hδL/(r−1). It is enough to consider h≤(log L)^r; above that threshold the span argument alone is stronger. The distinct cumulative addresses H={h₀,…,h_(r−1)} have discriminant product D=∏_(i<j)(h_j−h_i)≤h^[r(r−1)/2].

## Uniform interval sieve with the collision factor retained

Write ρ(p) for the number of distinct residues of H modulo p. If some ρ(p)=p, every occurrence contains the specific prime p at one of its named positions, leaving at most r possible starts. Otherwise, the uniform interval Selberg argument in the linked note gives the following bound for U occurrences, with constants depending on r alone:
$
U \ll_r \frac{S+1}{\log^r(2+S)}
\prod_{p\mid D}(1-1/p)^{-(r-1)} + O_r((S+1)^{1/3}).
$
Here are the details that keep the constant independent of the word. Use weight level z=(S+1)^(1/10). The quadratic error is O_r(z² log^O_r(1)(2+z)) because ρ(p)≤r, CRT bounds each interval error by ρ(d), and the usual Selberg coefficient majorant ∏_(p|d)(1−ρ(p)/p)^−1 is bounded by a fixed power of log z uniformly (admissibility handles the finitely many p≤2r). Potential tuple entries ≤z contribute at most rz exceptions, regardless of the translated interval. For the main term, form the finite Euler product ∏_(p≤z^c)(1−ρ(p)/p)^−1. In its expansion the expected log d is ∑_(p≤z^c)ρ(p)(log p)/p = O_r(c log z), so fixed small c leaves at least half its mass on d≤z, giving the same lower bound for the Selberg denominator up to a factor two.

Normalize each Euler factor by (1−1/p)^r. At primes not dividing D, ρ(p)=r and the normalized factor is at least one by Bernoulli's inequality. At primes dividing D it is at least (1−1/p)^(r−1), since ρ(p)≥1. Mertens yields the displayed uniform estimate. The uniform bound ∏_(p|D)(1−1/p)^−1 ≪ log log(9D) follows by splitting at max(2,log D): use the full Mertens product below the cut, and bound the log of the product above it by O(1) since D has at most log D/log 2 prime divisors. Thus in the short-word regime the loss is at most O_r((1+log log log L)^(r−1)).

Finally, if S≥L(log L)^r there is nothing to show. Otherwise the endpoint error is o(L), and log(2+S)≥log L; rearrange the uniform estimate with U≥δL. This argument keeps the collision cost and the automatic span from long words separate. The triple logarithm is an upper bound on the possible local-factor loss, not an assertion that the corrected prime-span lower bound is sharp.
