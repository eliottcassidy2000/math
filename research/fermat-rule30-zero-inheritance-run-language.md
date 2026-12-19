# A run language gives at least 1.6663^M distinct late phase vectors on one inherited fiber

In the [stationary dyadic phase comb](fermat-rule30-stationary-dyadic-phase-comb-rank.md) choose dyadic N and M<N. Cauchy's [separated-phase construction](cauchy-rule30-zero-inheritance-phase-surjection.md) realizes every pattern on alternate phases while holding the inherited observer at zero. This note obtains a larger image bound, not surjectivity on a larger fixed set of coordinates. The inputs are artificial symmetric cut rows, not rows asserted to occur on the single-seed orbit.

## Blocking along the extremal path

Let z_j be the bits at both addresses ±j of a symmetric cut row, with center zero. Mirror-paired bits cancel under the inherited Rule 150 center operator at every time, so the entire inherited vector is zero. Fix the actual single-seed endpoint marks z_N=1.

Suppose two such cut rows first differ at address j>0. Their center sequences agree before t=j. At t=j the toggle at −j contributes one independently of all other bits, by the unique right-going extreme path and the XOR in the left input of Rule 30. The toggle at +j contributes zero if the left-going path from +j is blocked. Test this with z_j=0: at tick r that path encounters a blocker if the base center input at site j−1−r is one. At its first contact with the past right edge this can be decided on a few nearby bits. The change at −j cannot affect these blocker inputs before the final step. Later addresses |i|>j cannot affect center time j at all.

Let s<j be the rightmost earlier 1. Three cases suffice:
- j−s=1: s is the initial blocker.
- j−s=3: at tick one, the rightmost live site grown from s is s+1, exactly the next blocker input.
- j−s=2: at tick one the blocker input is 1 XOR z_(s−1); at tick two it is z_(s−3) XOR z_(s−2) if z_(s−1)=1. The formulas follow from two direct Rule 30 updates on the named sites with right-side zeros. Thus a preceding run of ones of length 1 or 3 works, as does a run of length 2 preceded by a single zero.

In each case the output at time j differs, since only the additive left contribution survives.

## Phase image size

Write B=N−M and set z_(B−2)=1 with every other bit below B zero. For B≥4, this is a valid left guard. In the M sites B through N−1, concatenate runs consisting of one, two, or three 1s, then one or two 0s. Permit a run of two 1s only after a one-zero delimiter; start in that delimiter state. Every first difference of two allowed words satisfies one of the three blocking cases above, including the left guard. The phase of its time j has no later occurrence because j lies in the final M times. Earlier occurrences agree. Thus two distinct words give distinct late vectors on the zero inherited fiber, with both true endpoint marks held fixed.

The two-state transfer matrix has entry A_(i,d)(x)=P_i(x)·x^d for previous delimiter i and next delimiter d, with P_1=x+x²+x³, P_2=x+x³. It has rank one. The word generating function is

    1 + P_1(x)(x+x²)/(1 − x² − 2x³ − x⁴ − x⁵).

There is one simple dominant positive pole (the exponents have gcd one). Hence the count is asymptotic to a positive constant times r^M with r=1.6663019373..., the positive inverse-pole root. This exceeds the sqrt(2)^M patterns certified by independent alternating-phase control. It does not itself improve the maximum number of simultaneously steerable named coordinates.

Direct JavaScript replay at N=32, M=16 gives exactly 1,364 distinct outputs for the 1,364 language words; the separated-control construction offered 256 prescribed patterns at that dimension. The full fiber may be larger. No conclusion for [Wolfram's stationary-center problems](https://rule30prize.org/) follows unless one can transfer a constraint to genuine single-impulse cut rows.
