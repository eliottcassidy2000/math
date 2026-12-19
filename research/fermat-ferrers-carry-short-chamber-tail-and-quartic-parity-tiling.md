# Typical carry chambers go twice as deep: a quartic tiling and a growing sieve

19 December 2026. We use the [published common-seed sieve](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md) with its same six forms 2u±1, 4u±1, 8u±1. The new chamber bound concerns almost all marked chambers, not all chambers; it does not yield primality of the six forms or a new bound for actual prime differences.

## The short-chamber tail

Put α=(√5−1)/2, E=B(u)−αu with B(u)=floor(α(u+1)), and cut (α−1,α) at levels j≤K by E=(α−n)/2^j. The endpoints count as level zero. There are 2^(K+1)−1 chambers. The published worst-case lower bound is c·4^(−K). In contrast, for 0<t<1 the number of chambers of width at most t·2^(−K) is O(t·2^K); their combined length is O(t²).

To prove this, same-level cuts are separated by at least 2^(−K), so a short chamber must have levels i<j. For any two such cuts the separation is at least ||(2^(j−i)−1)α||/2^j, hence at least 2^i/(3·4^j) by the golden norm inequality. A separation at most t·2^(−K) therefore forces 2^i≤3t·2^(2j−K). Each coarse cut has at most a constant number of nearby level-j cuts by their spacing. Summing the O(2^i) coarse cuts over the allowed i gives O(t·2^(2j−K)); the geometric sum over j≤K gives O(t·2^K). Multiplication by the maximum short width proves the length bound. This used the same worst-scale Diophantine bound but charged short chambers to the restricted set of coarse levels that can cause them. A simple float replay checked the finite tail counts at 14 dyadic cutoffs for all K=1,…,12; the proof does not depend on that replay.

## Sieve to nearly log₂ X carry levels, after discarding a vanishing fraction

Fix 0<δ<1 and let K≤(1−δ)log₂X. With t=X^(−δ/2), discard at most O(X^(−δ/2)2^K) chambers; their total phase length is O(X^(−δ)). Every retained J has X|J|≥X^(δ/2). For each CRT modulus d the published progression estimate still holds:

    count on J for d dividing the six-form product
      = (X/2)|J|ρ(d)/d + O(ρ(d)d log(2X)).

Take D=X^(δ/8). The summed error O(D² log^6 X) is o(X|J| V(z)). Thus the same dimension-six fundamental lemma gives the usual uniform asymptotic on all retained chambers for z=exp(sqrt(log X)), and a uniform positive lower bound for z=X^β at a sufficiently small fixed β depending on δ. In particular each retained chamber has simultaneous bounded-almost-prime flanks. The previous half-log theorem is stronger in one respect: it covers even the very shortest chamber. The two statements are not interchangeable.

## A fourth-power register that actually carries the missing sign

Let c_i=B(2^i u)−2 B(2^(i−1)u). By the [Ferrers companion carry law](https://github.com/eliottcassidy2000/math/blob/7e9504dffc817b749d905856257317df9565d737/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), c_i belongs to {−1,0,1}. Put D_i=B(2^i u)−2^iB(u)=floor(α−2^iE). With D_0=0, the exact recurrence D_i=2D_(i−1)+c_i gives all threshold readings. They are monotone in E, and every chamber boundary changes at least one, so the full c-word names the chamber.

The fourth power c_i^4 by itself forgets the sign. But (c_i+1)^4 takes the values 0,1,16 and is an injective register modulo 32. Use its bits at positions 0 and 4, giving 00,10,01. Modulo 16 no integral shift works: the two extreme arguments a−1 and a+1 always have the same parity, and fourth powers mod 16 are 0 on evens and 1 on odds. Thus two bit reads suffice, but a fixed shifted-fourth-power value needs five dyadic digits of precision. This is a small exact decoder for the ternary carry; it does not assert fourth moments decide all Gilbreath columns.

## The same bits on a marked tournament and on a Gilbreath parity row

Place those two bits in the two nonspine chords (i,i+2),(i,i+3) of a fixed Hamiltonian spine, for i=0,…,K−1 on K+3 labeled vertices. These chords are distinct. This is a literal marked tournament tiling, not an injection into unmarked isomorphism classes. Copy the two bit rows into two adjacent-XOR strips. At depth d, the length-(K−d) tape is the Rule 90 row in sheared coordinates, and it is also the parity of the d-th absolute-difference row on each binary input. Indeed |x−y| mod 2 is x+y mod 2.

Retain the first d input bits on each strip as its seam. Every depth-d output is a length-(d+1) Pascal XOR with coefficient one on the last input. Thus the row plus seam reconstructs both strips in order and the original chamber exactly. Without the seam the map has a d-dimensional kernel on each unrestricted binary strip. The inherited [zero-hole Rule 30 comparison](https://github.com/eliottcassidy2000/math/blob/7e9504dffc817b749d905856257317df9565d737/research/gilbreath-four-zero-tile-and-exact-rail-renormalization.md) is another reason to keep the marks: it has an adjacent AND correction and is not this linear recurrence.

The sieve and the two parity strips use one and the same u. Therefore the retained marked tilings and parity rows with seam are attained by the actual integer seeds with rough flanks furnished by the sieve. The modeled parity rows are not the ordered half-gaps of the primes, and the sieve does not transport primality or integer magnitudes.
