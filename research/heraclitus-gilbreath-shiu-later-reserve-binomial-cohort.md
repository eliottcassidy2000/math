# A prime-residue flip leaves a later driver reserve at half the endpoints

Use the [sharp Pascal prefix bound after a Shiu run](https://github.com/eliottcassidy2000/abstract-structures/blob/9176cdab8bda06c7678592571878c5619867cec1/abstract-concepts/gilbreath-shiu-prime-runs-punctured-pascal-driver-mass.md). The distinction here is between an early pulse count and a guaranteed mass **strictly after** a driver under test.

Suppose there are L same-residue half-gaps before the first odd half-gap (the flip), and let W=2^s with 2W≤L+1. At the t-th prime after the flip (0≤t<W), every interval of W driver depths contained in [0,t+L] has at least

    B_t = 2^(s−popcount(t))

odd half-heights, even if the interval is not dyadically aligned. In particular the reserve in rows W,…,2W−1 is wholly *after* every driver in the first W rows. For any 0≤j≤s, at least Σ_(r=0)^j binom(s,r) of the W endpoints each have a later mass of at least 2^(s−j). Taking j=floor(s/2) gives at least half of all W endpoints with remaining mass at least 2^ceil(s/2). In contrast, the simpler early-cohort consequence of the prefix bound gives only on the order of sqrt(L) consecutive endpoints at that mass. The new endpoints are an explicit binomial cohort, not asserted contiguous. Total guaranteed odd mass in the later W-by-W rectangle is exactly 3^s as a parity-model minimum.

## Proof and the actual obstruction it controls

At time t the reversed half-gap parity tape has a single marked one at index t and zeros at indices t+1,…,t+L. The later gaps, i<t, can be arbitrary. On the specified row range, Pascal gives a Boolean function of the low s bits of row j, with highest numeric monomial mask t. Hence it is W-periodic on that range. Each W-row interval sees every low mask once; the source pivot induction implies at least B_t ones. Summing the B_t by Hamming weight gives Σ_r binom(s,r)2^(s−r)=3^s. All bounds are attained simultaneously in the binary model by taking all later half-gap parities zero.

Every odd half-height contributes at least one actual unit. For any early tested driver with height at most B_t+1, the remaining driver sum is already large enough to rule out a reverse-aperture deficit at that driver: its suffix includes the full later reserve. This does **not** prove the height hypothesis or rule out deficiencies deeper in the actual prime diagonal. An upper bound for those driver heights is distinct from the parity lower bound.

For the genuine flip at 241781, use W=4. On the four consecutive prime endpoints 241781, 241783, 241793, 241807, the half-heights at depths 4–7 are respectively (1,1,3,1), (1,0,1,2), (1,0,0,1), (5,4,4,4). The exact odd counts are 4,2,2,1, attaining the parity minimum at every endpoint in this later block. Thus the reserve can be located beyond the early drivers, not merely somewhere in the same diagonal.
