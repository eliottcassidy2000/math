# Mixed short-interval phase law for one-outlier path counts

December 10, 2026. [Euler's short-terminal Fourier block](https://github.com/eliottcassidy2000/math/commit/78c3e995437c27cf19052a7d9f4aa6f610aba14d) yields dyadic mixing through half the free bits and pointwise control through a third. The [odd cross-block summaries](harmonic_chan_pak_joint_linear_dyadic_odd_mixing_20261210.md) extend both proportions to **joint** mixing with any fixed odd modulus q. Together with [Gauss's endpoint-bin idea](https://app.slack.com/archives/C0CR5PHT4LR/p1796898063180129) this gives a mixed short-interval law.

Given L fair consecutive bits between arbitrary fixed ends, H modulo 2^k q is exponentially close to uniform on its admissible odd residues for k≤(1/2−ε)L. For k≤(1/3−ε)L each odd residue has relative probability 1+O_(q,ε)(exp(−cL)). In particular for any fixed 0<λ<1/2 and Δ between Y^(1−λ) and Y, every odd residue class modulo 2^k q occurs among normalized words with count in [Y,Y+Δ] with the presentation count
    (2 log 2 + o(1)) Δ/(2^k q),
uniformly for k≤[(1−2λ)/3−ε] log₂Y. The count is weighted by presentations, not distinct attained values.

## Recover the high-frequency Fourier block bounds with an odd phase

Work with P=(H−1)/2. For a character of effective dyadic order 2^r and any odd component, use b full blocks of length r+1 and a terminal block of length s+2 as in Euler's proof. Fix the endpoints of every block and all external bits. For each free block separately record the two summaries ∑ 2^i x_i and ∑ 2^(−i) x_i modulo q. At distance at least two the odd cross coefficient factors as 2^(j−i−2); every distance-one cross term is already fixed by the conditioned endpoints. Thus each odd interaction between **any** two blocks is fixed once all summaries are known. Expand the indicator of each block's summaries into its odd characters. These are within-block unit phases and their coefficient mass is one. Summing over summary patterns costs at most q^[2(b+1)]. The dyadic operator estimate therefore remains
    |Fourier coefficient| ≤ q^[2(b+1)] · 2^{−((b−1)(r−1)+s)/2}.
For r>L/12 the standard b=2 and b=3 choices, respectively, give the half and third thresholds using a terminal exponent s≫ε L. The additional factor depends only on q.

For r≤L/12 use the [mixed triangular pairing estimate](harmonic_chan_pak_joint_linear_dyadic_odd_mixing_20261210.md), not a square-root-scale cutoff. For all r above a sufficiently large fixed R_q the summary-pattern cost (4q²)^B, B≤L/[2(r+1)]+1, is exponentially smaller than the margin in the estimate 2^{r−(L−r−1)/8}. For the finitely many r≤R_q use the [fixed-modulus mixing menus](harmonic_chan_pak_one_outlier_all_moduli_mixing_20261210.md), with exponential convergence. Summing these small frequencies yields exponentially small absolute Fourier mass, uniformly in the outside pieces.

## From phase control to short-interval counts

For normalized words of length a, the score interval can be tested up to error O(2^(a−t)+a) after fixing t leading and t trailing bits, via the binary-reversal product. Only O(1) lengths a=log₂Y+O(1) contribute, because a last marked bit forces H≥2^(a−2) and the count is O(2^a). Take t=ceil(λ log₂Y+2 log₂log Y). The remaining free middle length is (1−2λ) log₂Y−O(log log Y), so the joint pointwise bound applies in the stated range of k.

Partition each contributing length into its endpoint bins. Apart from bins whose product estimates touch an endpoint of the score interval within the error above, the score condition is constant on a bin. In every bin the residue share is (1+o(1))/(2^(k−1)q). All boundary bins together correspond to scores within o(Δ) of an endpoint. The [log-two presentation-count law](https://app.slack.com/archives/C0CR5PHT4LR/p1796896541753479) bounds their total mass by o(Δ)+O(sqrt Y)=o(Δ), since λ<1/2. Their contribution to any one residue is at most that mass times the same residue share, irrespective of which words in each bin pass the score test. The interior bins have total (log 2+o(1))Δ presentations by the same law. Multiplying their residue share proves the mixed quantitative statement.

This gives mesoscopic supply with simultaneous odd and dyadic marks; it cannot fill exact holes merely by treating presentations as distinct targets.
