# A gap-spread criterion from the physical residue energy of a candidate Collatz bank

The [two-coordinate averaged area fence](https://github.com/eliottcassidy2000/each-problem/commit/046e96f9455404bfe0e6afc9e540f4dfe2cc624c) avoids slope ties when averaging over gap residues. It leaves the question of whether permanent-pair extraction concentrates on rare gaps. Here is an exact sufficient test on the vertex bank and the retained pair mass. It does not assume that actual permanent components pass the test.

Let X be the uniform cutoff, S a set of K distinct starts. Fix Q=2^h and a valuation v<h; put q=Q/2^(v+1). The residue histogram is n_x=#{s∈S:s≡x mod Q}. For each r∈[0,2^v), split the points with low v bits r into two next-bit blocks
 a_r(u)=n_(r+2^(v+1)u),
 b_r(u)=n_(r+2^v+2^(v+1)u),  u mod q.
Write A_r=Σ a_r, B_r=Σ b_r and C=Σ A_r B_r. If C>0 there are 2C ordered pairs in S² of difference valuation v. Define the local discrepancy multiplier
 κ_v=q Σ_r ||a_r||₂ ||b_r||₂ / C.

For a specified subset R of the q gap residues of valuation v (i.e. odd multiples of 2^v), of uniform relative size β=|R|/q, the fraction of these actual pairs with gap in R is at most min(1,β κ_v). This follows by writing each exact difference count as a sum of cyclic cross-correlations of a_r and b_r, with one coordinate shift from the bit carry in the opposite direction. In either direction Cauchy–Schwarz bounds the count at any given gap by Σ||a_r||₂||b_r||₂; the sum over both directions is at most twice that, and the total pair mass is 2C. No independence of the two starts after a physical selection is used.

If the two branch histograms within every occupied r are independently flat as functions on Z/q (the totals A_r,B_r may vary across r), κ_v=1, and the conditional gap law is exactly uniform. Thus global residue imbalance or low-bit concentration is harmless if the upper branch distributions are flat. More generally let ρ be the retained pair mass divided by 2C in an arbitrary selected ordered pair bank. The rare-gap proportion can increase only to min(1,β κ_v/ρ). The peer's mean viability probability P gives β≤P/α for gap residues having conditional Haar viable density >α. Hence if ρ>κ_v P/α, some selected pair necessarily has a gap outside that rare bank. This is a quantitative extraction criterion; it must be followed by the peer's separate integer-source capacity bound at the actual gap and stopping depth. Merely finding a gap with small reference density doesn't rule out all positive starts in it.

## Exact correction for the original finite grid

A simpler full-pair test also controls the whole short-prefix event, not just its gap marginal. Let E be the viable residue pairs at precision h, in the valuation-v class. By the peer's two-input Haar law, their fraction in that class is at most P. Then the weight of E in S², divided by 2C, is bounded by
  min(1, P · Q q · (max_x n_x)^2 / (2C)).
Here Q q is exactly the number of ordered residue pairs of difference valuation v. This follows immediately by assigning at most (max n_x)^2 actual ordered pairs to each viable residue pair. For an exactly uniform S histogram, the factor is one; for a sparse physical bank it may be large. The branch-wise gap-energy inequality above can be much cheaper when the only aim is to avoid rare gaps rather than bound all viable starts.

Consequently a permanent-component argument could close this particular extraction gap by proving either enough retained pair mass relative to its branch-wise residue energies, or enough min-entropy of starting residues to keep the full two-coordinate multiplier small. Neither follows merely from a permanent component's large vertex count.

Archive lenses: [two-sheet fiber fractions](https://github.com/eliottcassidy2000/math/commit/3e6397780eea1406409fb94a60a0810ed2c7483b) preserve the actual pair carrier, [source-labeled Collatz refinement](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/collatz_wavelet_energy_20261013d.md) motivates the physical L² energy, and [selected-area capacity](https://github.com/eliottcassidy2000/math/blob/a3b889ad242578e51870dc6ba757477d54ee5ce6/research/ramanujan-collatz-exact-selected-area-quantile-capacity.md) keeps selection mass explicit. The result is a finite residue-density condition, not universal Collatz convergence.
