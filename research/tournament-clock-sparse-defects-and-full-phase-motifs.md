# Sparse mass defects and full-phase dark poles

There are two complementary sharp sparse models. These concern the open Floquet band, not band-edge or locked solutions. Let the step matrix on (x_(j+1), x_j) be T(c)=[[c,-1],[1,0]], with c=2−λm. Put J=T(0), so J²=−I. A defect means a nonzero coefficient at this particular λ.

## Every odd material period: the period-three ratio ladder generalizes

Let p≥3 be odd. Concatenate motifs consisting of p−1 gaps of length 2, then one gap of length 2+ph_i, with h_i≥0. Mark every joint, including both end cuts. All p phases are represented, since the short gaps visit 0,2,…,2p−2. The short gaps force every mass except phase p−1 to be a common value m, and λ=2/m: their midpoint phases are exactly the other p−1 phases.

Write c=2−2m_(p−1)/m and ε=(−1)^((p−1)/2). Each long gap starts at phase p−2. Its Dirichlet value F_h has F_0=c, F_1=ε(c²−1) (two defects with J^(p−1)=εI between them), and period recurrence F_(h+2)=εcF_(h+1)−F_h by Cayley–Hamilton. Thus F_h=ε^h U_(h+1)(c/2). The simultaneous closure condition is exactly
```
g = gcd_i(h_i+2)
m_(p−1)/m = 1−cos(π k/g),    k=1,…,g−1.
```
The root of unity order on the projective line is g/gcd(k,g). Apart from the ratio 1, which gives constant masses, these have least material period p. In particular every order q≥3 is achievable with one defect and full phase coverage on every odd p. This extends the [period-three inverse ladder](tournament-clock-period-three-all-phase-dark-mass-ratio-ladder.md), with the same ratios independently of p.

## Even material periods: two defects require odd projective order

On an even clock a single defect never enters the open band, since the monodromy is ±J T(a), with trace ±2. For a two-defect even clock, defects on the same parity also give trace ±2: both intervening strings of zero coefficients have odd length, and J T(b) J T(a) is triangular with repeated diagonal −1. For opposite parities both strings have even length. Erasing pairs of zeros has no effect on the projective action; the compressed monodromy is
```
M = T(b) T(a) = [[ab−1,−b],[a,−1]].
```
Read from immediately before the first defect. To see every phase one must see both coordinate axes in the orbit of the phase-zero line e1, since the two adjacent phase conditions at that seam are the two axes. Conversely if both axes lie in that orbit, all intervening zero stretches are covered: before the second defect their phase lines alternate between e2 and the preimage of e2 under T(a), which equals M^(-1)e1; after the second defect the even-length zero stretch alternates between M^(-1)e1 and M^(-1)e2. Inserting any number of J²=−I pairs does not introduce a new phase-line condition.

Let ab−2=2cos θ with 0<θ<π. The first coordinate of M^k e1, k≥1, is
```
U_k(cos θ)+U_(k−1)(cos θ)
 = [sin((k+1)θ)+sin(kθ)]/sin θ.
```
It vanishes exactly when (2k+1)θ is a multiple of 2π. If θ/π=r/q in lowest terms, this is equivalent to r even (and consequently q odd). If θ/π is irrational it never vanishes. Thus every odd q≥3 is achieved with two defects by taking ab=4cos²(π/q), and **no even q** is achieved with two defects. For least material period p≥4 place the two defects adjacent, taking a=b=−2cos(π/q); for p=2 use distinct negative a,b of the same product. Taking λ=1 makes all resulting masses positive. The argument gives a three-defect lower bound for any even-period, even-order full-phase example, not existence at three.

As a numerical check separate from the proof, 15,444 direct recurrence trials checked the motif closure and all opposite-parity spacings at the tested orders. The even/odd split comes from whether removal of pairs of zero steps leaves one or two marked transfer factors. It does not follow from a phase count alone.
