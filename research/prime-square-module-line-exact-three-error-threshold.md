# Exact three-line decoding threshold for prime-square translation tournaments

This extends [Shannon's marked subgroup classification](https://github.com/eliottcassidy2000/math/blob/a718a06b1473e7087a2d90db08c4257081c74e2b/research/shannon-level11-prime-31-translation-subgroup-normalizer-orbits.md) and [Euler's exact p=5 two-error census](https://github.com/eliottcassidy2000/math/blob/fff28bf0d27b240465f5a215208d00e5b7b537e6/research/euler-level11-module-lines-two-error-list-decoding.md). The results hold for every odd prime and need no board enumeration.

Let p=2h+1, V=F_p². A board is an odd sign function on V minus zero; there are N=(p²−1)/2=h(p+1) physical slots, one per ± pair. For a line H, the module locus C_H consists of odd sign functions constant on each nonzero coset of H, with unrestricted odd sign function on H itself. Thus C_H has 2^(2h) words. For each received board define its distance to H as Hamming distance to C_H (not distance to a unique transmitted board).

## Pair distance and midpoint census

For distinct lines H,K choose coordinates so H is x=0 and K is y=0. Their outside signs are f(x),g(y), odd sign functions on F_p*. For x,y nonzero exactly half of all ordered pairs have f(x) != g(y). After identifying ±, these contribute exactly d=h² mismatches. The remaining axis coordinates can be matched by choices of the two internal signs. Therefore min distance between C_H,C_K is d. At this minimum the two boards agree on both axes, which determine f,g and consequently the unique pair of boards from the axis labels. There are 2^(2h) possible closest pairs.

If h is even, at radius d/2 the intersection of the two module-line balls consists of exactly

    M = 2^(2h) * binom(d,d/2)

received words. They are midpoints of closest pairs, and their unaltered axis signs determine the pair uniquely. Thus no duplication occurs in this count.

## Exact triple threshold: triangular sign holonomy

Fix any three distinct lines H,K,L with L given by y=cx, c nonzero. A board from the third locus has outside sign k(y−cx). At each t chosen from one representative of ± in F_p*, compare three signs

    f=f(t), g=g(ct), k=k(ct).

On L, H and K see f and g. On H, K and L see g and k. On K, H and L see f and −k. The three equalities f=g, g=k, f=−k cannot all hold: this is an odd sign holonomy on the named triangle of lines. Each of these exterior disagreements contributes at least one further mismatch to the pair distances that involve the line containing that coordinate, because its internal sign cannot match both disagreeing signs.

Every pair already contributes d off its two axes. Hence for any three boards A,B,C from the three loci,

    dist(A,B)+dist(B,C)+dist(C,A) >= 3d+h.

A received word within R of all three would have pair-distance sum at most 6R. Consequently R>=ceil((3d+h)/6).

This lower bound is attained. For each of the h representatives t, choose signs so exactly one of the three constraints fails. Choose the internal sign on its axis to match one of the two disagreeing signs, making exactly one extra pair mismatch. On the other two axes the internal signs match both. The choice of failed constraint and internal sign permits assigning this one extra mismatch to any prescribed pair, independently at each t. Distribute the h extras as evenly as possible among the three pairs: e_AB+e_BC+e_CA=h. Their distances are d+e_AB, d+e_BC, d+e_CA. Take the coordinatewise majority sign of the three boards. Its distance to A is (d+h)/2−e_BC, and cyclically. The largest distance is exactly (d+h)/2−floor(h/3)=ceil((3d+h)/6). All signs remain odd under negation. Therefore the first radius at which THREE different module lines can survive is exactly

    R3=ceil((3h²+h)/6).

In particular for every p=1 mod4, there are no triple overlaps at the first pair ambiguity radius d/2. This generalizes the p=5 observation and isolates the geometric reason, rather than counting all masks.

## All received words at the first ambiguity threshold (p=1 mod4)

For a fixed line H, the h nonzero opposite-coset groups each have p slots, after signing representatives consistently. Distance to the locus is sum of the h minority counts; the h internal slots are unrestricted. Its radius-R ball therefore contains

    S(R)=2^(2h) * sum_{j=0}^R [z^j] (sum_{u=0}^h binom(p,u) z^u)^h.

Set R=d/2. No triple overlaps occur by the theorem. Thus the respective numbers with zero, one, or two compatible lines are

    D=binom(p+1,2)*2^(2h)*binom(d,R)
    exactly two = D
    exactly one = (p+1)*S(R)−2D
    zero = 2^N−(p+1)*S(R)+D.

At p=5 these are 160,2496,1440 with R3=3, precisely Euler's 4096-board result. At p=13 the two-line count is 3382629631180800 out of 2^84, pair threshold18 and triple threshold19 (fraction about 1.74878e-10). At p=17 the thresholds are 32 and 34. For p=3 and 7, where h odd, pair and triple ambiguity occur at the same integer radius ceil(d/2). For p>=11 with h odd the triple threshold is strictly later.

## Transfers

- [July tournament-Pfaffian parity law](https://github.com/eliottcassidy2000/math/commit/db01969c8ef7eda376f1e765aeb98c9dcd244c65): the three comparison signs make the obstruction visible on a triangle, whereas the two-line distances alone do not see it. This is a sign-holonomy application, not an additional Pfaffian identity.
- [Log-weighted Ferrers gluing](https://github.com/eliottcassidy2000/math/commit/1d0cdde1d2ab8c1f666808150888c82c9de19c9d): the radius formula is exactly an integer budget with three loads differing by at most one. The proof retains the marked extras rather than rounding the mean.
- [Self-converse matrix fold](https://github.com/eliottcassidy2000/math/blob/e6fcffbe61f15defc89357acdc36fc0f339f98f7/research/self-converse-tournament-folded-binary-matrix-and-ratio-max.md): the signed ± slot is the actual direction bit on the translation board; a decoding guarantee concerns the line class, not recovery of the full underlying board.

These are exact noisy-decoding laws for the elementary abelian regular sector, not a proof of a global A000568 formula or a newform identity.
