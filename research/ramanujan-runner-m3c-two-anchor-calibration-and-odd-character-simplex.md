# The runner M3c chart: two anchor reads at 14 and an odd-character simplex

The earlier [M3c score-frieze recovery](https://github.com/eliottcassidy2000/math/blob/3f08bd3ac027749a02eb2e3b4d5ec0945be898f4/research/m3c-frieze-tournament-simplex-exact-score-recovery.md) retains weighted differences of scalar scores. Here we inspect the actual [runner implementation](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/04-computation/lrc14_tourmap_character-spectral_kps-S2-wf.py) and ask what the score measurements can recover of the **input speeds** before a frieze or simplex is formed. This M3c is neither MC3 cycle division nor rank-three Max-Cut.

## What the clock forgets before scoring

Extend the same half-circle convention to a clock of size 2p, p an odd prime. Sample all units a mod 2p and put R_v(a)=+1 iff va mod 2p is greater than p, and −1 otherwise. The classes v=0,p both give the constant −1. At every other speed, shifting v by p complements the profile, as does replacing v by −v. Thus v and p−v give identical profiles, without a change of anchor. Choose even representatives v=2b, with b mod p. For b≠0 these are exactly the multiplicative translates of g(x)=+1 for x>p/2 and −1 for x<p/2 on the nonzero residues. The stabilizer of g is trivial: a unit preserving {1,...,(p−1)/2} must preserve its sum, which is −1/8 mod p and is nonzero. Hence there are exactly p profile classes, with no further equality beyond the displayed involution.

For a named calibration speed u, read s_u(v)=sum_a R_u(a)R_v(a), as in the source before taking differences. Equivalently obtain it from M3c's weighted margin against a pinned constant-profile speed, which has score zero against any nonconstant anchor. These are separate calibration runs, not a claim that the code chooses multiple slowest runners in one run. The full bank separates p classes: a nonconstant profile uniquely attains p−1 in its own anchor, every constant score is zero, and profile twins can never be separated by any such vote.

## The sharp bank at clock 14

Using even representatives, direct substitution gives
```
v         0    2    4    6    8    10   12
s_1(v)    0    2    2    6   −6   −2   −2
s_3(v)    0   −2    6    2   −2   −6    2
```
Thus two named score anchors recover all seven classes. One cannot: for a nonconstant anchor both sign profiles are odd under a→−a, so its nonconstant scores occur in steps of four between −6 and 6, together with zero for the constant class. A constant anchor is constant on all six nonconstant profiles. The seven ordered pairs in the table are distinct, not a claim about recovering all fourteen physical speed labels. Numeric tie-breaking in the original arc rule can still distinguish identical-score inputs if their speed labels are already supplied.

## The simplex of all odd-character directions

For each odd multiplicative character χ mod p put H(χ)=sum_{a=1}^{(p−1)/2} χ(a) and S(χ)=sum_{a=1}^{p−1} a χ(a). Reducing 2a into [1,p−1] gives
```
χ(2)^(-1) S(χ) = 2 S(χ) + p H(χ).
```
The odd-character factor (χ(2)^(-1)−2) is nonzero, and S(χ)=−p L(0,χ) is nonzero by the primitive odd functional equation and L(1,bar χ)≠0. This is the classical [odd-character Bernoulli determinant mechanism](https://resolve.cambridge.org/core/services/aop-cambridge-core/content/view/25BBF103DACD6B51D6AD5F3BAA551E1B/S0027763000007959a.pdf/formulae-for-the-relative-class-number-of-an-imaginary-abelian-field-in-the-form-of-a-determinant.pdf); no GRH is needed. Since the multiplicative Fourier coefficient of g is −2H(χ) on every odd character and zero on the even characters, its translates span the full odd subspace. One sign representative from each antipodal pair gives exactly (p−1)/2 vectors, so it is a basis. Those representatives together with the zero score vector form a genuine simplex in that odd subspace. Taking all nonconstant profiles instead gives its centrally symmetric cross-polytope carrier, not a larger simplex. Exact Bareiss tests of the half-size sign matrices through p=97 agreed; at p=7 the matrix (g(ab)) for a,b=1,2,3 has determinant 4.

This distinguishes three things the larger discussion was conflating: the runner's finite score calibration, the signed edge frieze recovered from marked score differences, and the simplex made from independent **profile directions** rather than from a single scalar ranking. It neither supplies a geometric wire nor computes general MC3 division.
