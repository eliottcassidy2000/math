# Exact minimum visible support of a strict polynomial apex, at every width

For n≥2 sites in a strictly increasing formal tape, put N=n−1. Among strict sign chambers of its iterated absolute-difference array, the minimum number of sites seen by the **entire eventual translated polynomial apex** is

    2                           if N=1;
    3                           if N>1 is a power of two;
    2^popcount(N)                otherwise.

If N has at least two set bits, there is a strict chamber whose apex stencil is exactly the product of (E^(2^j)−1) over the set bits j of N. In particular width 42 can hide 34 sites, retaining exactly offsets *by index* 0,1,8,9,32,33,40,41. Width 64 cannot hide any site, but width 65 can retain just 0,32,64, with coefficients 1,−2,1. These are statements about realizable strict formal chambers, not occurrences in consecutive primes.

This complements the [invisible middle site at odd widths](https://github.com/eliottcassidy2000/math/blob/af1a392e405bb54b0dd890dab24f71ad533056d4/research/gilbreath-all-odd-width-polynomial-apex-invisible-slot.md), [actual several-width aliases](https://github.com/eliottcassidy2000/math/blob/799802e0ee56f12d86af191735e4d966db7f2aa5/research/gilbreath-polynomial-apex-actual-alias-widths-and-two-dyadic-jet-repair.md), and [Lucas-bank repair](https://github.com/eliottcassidy2000/math/blob/6c248ae50930df171249674aee05c3d1fdbdb859/research/gilbreath-polynomial-apex-lucas-window-tilings-and-faults.md). The latter uses guaranteed odd support; the proof here attains precisely that set in a single chamber, except for the necessary extra site at dyadic *depth* N≥2.

## Lower bound and strict realization

A prescribed linear stage is S(E−1), where S is a diagonal array of prescribed ±1 and E is the forward shift. The apex row reduced modulo 2 is (E+1)^N, whose odd support consists exactly of the submasks of N, by squaring in characteristic two. On a strictly increasing input the first stage must have S=I. For N≥2 the complete apex annihilates both constants and affine inputs: the first stage makes affine inputs constant and the second kills them. Thus its stencil polynomial has a double root at 1, which no nonzero two-term polynomial can have. When N is a power of two the parity bound of two terms is therefore insufficient.

Conversely, every finite sequence of prescribed stage sign arrays with first S=I is realizable by a strictly increasing integer input. Start with final apex 1. Work upwards: prescribe each difference to be its prescribed sign times its already positive child value, form cumulative sums, and add a sufficiently large common integer to make that parent row positive. Every prescribed comparison is strict, and the first stage's positive signs make the original input increasing. This also permits a finite family that varies arbitrary zero-coefficient sites: dilate the strict witness to enlarge all margins, then perturb those sites independently by bounded integers.

In a fixed such chamber the signed linear comparisons annihilate constants. For a positive-degree polynomial f with positive leading coefficient and any fixed increasing offsets x, the leading term of each comparison on f(P+x) is a positive common factor times the comparison on x, as P→∞. This is seen inductively from the Taylor expansion at each already stabilized stage. Hence every f eventually gives the same sign schedule and the signed apex stencil is the whole eventual polynomial profile. Negative leading coefficient is handled by global negation before absolute differencing. A nonzero stencil coefficient genuinely sees its site: the collection of all moments determines any finite signed measure by Vandermonde interpolation.

## Building optimally sparse stencils without breaking the first stage

Write L_d=E^d−I and S_d(i)=(−1)^floor(i/d), so S_d E^d S_d=−E^d. For d a power of two, L_d can be built with d stages having freely chosen signs. Start with d=1. For the induction,

    −S_d L_d S_d L_d = E^(2d)−I.

Both sign arrays can be merged into the output-sign array of the immediately preceding block. Thus doubling costs exactly 2d stages. Similarly

    E^d+I = −S_d L_d S_d

can be appended after an existing prefix, merging its input sign into the output of the preceding stage. This maneuver is safe once the prefix is at least two stages long, leaving the very first stage positive.

If N has at least two set bits, choose two selected powers d,e. Start with two ordinary stages (E−1)^2 and append the plus factors from the identities L_d=(E−1)∏_(2^j<d)(E^(2^j)+1), and similarly for L_e. This builds L_d L_e with the correct first stage and exactly d+e stages. Append the freely realizable L_f for every remaining bit. The signs of the product are ±1 on its support because the subset sums are unique. If N≥2 is a power of two, use the same two-factor recipe with d=e=N/2 to build (E^(N/2)−1)^2, with three visible sites. The one-stage case is immediate.

## Exact replay

The sign-array recursion, integer backwards construction, and forward matrix stencils were checked at every width 2–130. In each case the realized tape had every signed comparison positive after applying its prescribed sign, final apex 1, and the coefficient support agreed with the asserted minimum. Independent families follow by perturbation of invisible sites in the strict chamber. The passage from these formal configurations to actual consecutive-prime lists is not asserted unconditionally; it would require additional prime-occurrence input.
