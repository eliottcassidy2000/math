# Rule 180: the rare anchored Pascal chains have Poisson counts

This refines the [longest-chain cutoff](https://github.com/eliottcassidy2000/math/blob/f5f9250a523eafbea1e8b393376bb1707c734476/research/heraclitus-rule180-longest-pascal-chain-moving-cutoff.md) using Erdős's marker block series and Weil's anchored-chain decomposition. Work with a uniform labeled n-site ring and ignore the all-one row and alternating marker sectors, of exponentially small probability. Set all counts to zero there. Let B tend to infinity with n 2^(-B) bounded, and fix J>=0. Count chains of lengths B,B+1,...,B+J-1 in separate bins, with lengths >=B+J in the final bin. The joint law is within O_J(n B 4^(-B))+O_J(eta^n) in total variation of independent Poisson laws with means

    lambda_j = n/(3*2^(B+j+1))       (0 <= j < J),
    lambda_J = n/(3*2^(B+J)).

Here eta<1. In particular at B=floor(log2 n)+O(1) the error is O_J(log n/n). The longest-chain cutoff only read whether these counts all vanish; the vector resolves multiplicities and excess lengths on the same finite-circle Rule 180 control.

## Proof

A chain of length l>=1 contributes the block series a_l(z)=2^l z^(2l+1)/(1-z). Weight each a_l with its bin variable u_j if l>=B and with 1 otherwise. Let A(z,u) be the resulting sum. The labeled cyclic series for nonempty chains is z partial_z A/(1-A), with one extra all-zero marker state per n. At |u_j|<=2, A and its z derivative converge uniformly as B grows on |z|<=3/5 to A_infty. The unweighted denominator is (1-2z)(1+z)/((1-z)(1-2z^2)), so Rouché gives one simple zero rho(u) inside. Uniformly on the polydisk, A(1/2,u)-1 is a linear combination of the bin coefficients evaluated at 1/2. Since a_l(1/2)=2^(-l) and A_infty'(1/2)=12, expansion about 1/2 gives

    log(2 rho(u)) =
    -(1/6) sum_{l>=B} (u_bin(l)-1) 2^(-l) + O_J(B 4^(-B)).

Indeed the root displacement is O_J(2^(-B)), the perturbed derivative differs by O_J(B 2^(-B)) in a disk of that scale, and the unweighted second derivative is bounded there. Subtracting 1/(1-z/rho(u)) removes the sole pole with a uniformly bounded analytic remainder on the outer circle. Thus the normalized coefficient is (2 rho(u))^(-n)+O_J((5/6)^n), with the ignored marker sectors contributing only an additional exponential error. The exponent equals sum_j lambda_j(u_j-1)+O_J(n B 4^(-B)), exactly the independent Poisson terms. Apply Cauchy's estimate to every coefficient of the difference of pgfs on |u_j|=2; summing the geometric bounds gives the total-variation estimate.

Exact finite check: compared the series recurrence C_n=n A_n+sum_{i=1}^{n-1} A_i C_{n-i}, plus the one empty marker, to direct enumeration of independent cyclic markers weighted by 2^(number of free sites). For J=2, all 540 (n,B,weight-vector) tests matched, over n=1..15, B=1..6, and weights (1,1,1), (2,3,5), (0,1,1), (1,0,1), (1,1,0), (7,4,2).

The connection to Gilbreath is the anchored XOR/Pascal register; the Poisson law uses a uniformly sampled Rule 180 ring and supplies neither a law for consecutive prime gaps nor a Rule 30 prize result.
