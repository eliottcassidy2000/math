# Ordinary Rule 30: inverse fibers of the first nonlinear correction

This is about **three physical ticks with no complement reset**, not the [Rule 120 short-cycle census](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-reversible-hole-clocks-and-fibonacci-short-cycles.md). [Cauchy's forward gap law](https://github.com/eliottcassidy2000/math/commit/a1d58f6566b84069c95fa0288d7c24bce6616fb3) supplied the exact local observable. The new question is what it remembers.

Start with actual bits 1+x, where the holes x have no adjacent ones. Ordinary Rule 30 is a XOR b XOR c XOR bc. The first physical tick changes the background from 1 to 0 and gives a shifted x. At the second tick, again with no correction, the result up to the same recorded shift is s_i=x_(i−1) XOR x_i XOR x_(i+1). The third-tick error against the additive predictor based on this second row is the marked mask e_i=s_i s_(i+1). The complement-reset variant instead evolves by a XOR bc straight from the first tick, and isolated holes there translate forever. The following inverse is for e, not an inverse from the unmarked scalar correction count.

## Invert by retaining one bit per corridor

If two consecutive holes in x are distance g apart, then the corresponding s pattern consists of their endpoint ones, plus a one immediately inward from each endpoint when g≥3. For g=2 the two would-be inward ones cancel. Thus a maximal s run of length at least two consists of holes spaced by 3, extended by one site at an end iff the outside gap at that end is ≥4. An isolated one of s is itself a hole, and its two outside gaps in x are both 2.

For a nonconstant cyclic e with n≥3, list its one-runs and following zero-runs in marked order. Write R_j for the one-run length and Z_j for the following zero-run length. Each Z_j must be ≥2, since two consecutive s runs of length ≥2 need a separating zero. Give corridor j a bit b_j. Zero denotes a chain of 2-gaps across the corridor; one denotes a single gap of length ≥4. These are all possibilities: any intermediate isolated s one has both adjacent gaps 2. If b_j=0, Z_j must be even, and the holes between the marked s runs are forced at distances 2. If b_j=1, the gap between the last and next hole is Z_j+2, and there are no intermediate holes.

The complete equations are
~~~
b_(j−1)+b_j = R_j mod 3   (residue represented by 0,1,2);
b_j=1 whenever Z_j is odd.
~~~
A one-run of e supported on cells [a,a+R−1] comes from the s run [a,a+R]. Its first hole is a+b_(j−1), its last is a+R−b_j, and in between the spacing is 3. This constructs every seed from a valid bit assignment and proves sufficiency of the conditions.

* Every nonconstant cyclic mask has zero, one or two preimages. Two occur exactly when every R_j is 1 mod 3, every Z_j is even, and the number of runs is even. A 0 or 2 residue pins the two bits; a 1 residue alternates them, leaving only one global phase when no pins occur.
* The all-zero mask has the empty input and, for even n, the two alternating inputs. The all-one mask has three inputs if 3 divides n, and none otherwise: s is identically one, so every gap must be 3.
* On the whole line with finite support, outside corridors are both long, so the first b is fixed. Thus the marked third-tick correction mask uniquely identifies **every finite isolated-hole seed**, including the empty seed. This remains true up to simultaneous translation. It does not extend to the correction count alone.

## The two kinds of cyclic collision

In a two-seed mask, the two profiles s already agree iff every Z_j=2. When some Z_j≥4, a 2-gap corridor contains isolated s ones absent in the other phase; e erases them. For example at n=6, holes {0,4} and {1,3} both give ones at e sites {0,3}, with the same full s. At n=8, holes {0,4,6} and {1,3} give the same e sites {0,3}, but have different s and even different numbers of holes.

For labelled rings let G(z)=z³/((1−z²)(1−z³)). This enumerates one pair of admissible positive and zero runs for a double fiber. For a fixed positive even number r of pairs, choosing a marked starting run counts each mask r times; there are n choices of its site. The number of nonconstant two-preimage masks is therefore
~~~
−(n/2) [z^n] log(1−G(z)^2).
~~~
For the subfamily already colliding in s, replace G by z³/(1−z³). This gives (3/2)(2^(n/3)−2) when 3 divides n, and zero otherwise (n≥3). At width 12 there are 45 two-seed nonconstant masks: 21 already alias at s, and 24 are merged by the nonlinear-product read. All isolated-hole inputs through labelled width 19 were enumerated against the corridor conditions. The first nonconstant collision occurs at width 6.

The sharp growth of the nonconstant double-mask count is (1/2)rho^(−n), where rho≈0.6974704979 satisfies G(rho)=1. Indeed the ordinary generating function for the counts is z G G′/(1−G²), with leading term (1/2)/(1−z/rho) at its unique smallest-modulus pole. Uniqueness follows because the support of G contains exponents 3, 5 and 6, whose pairwise differences generate the integers, so equality in the triangle inequality forces positive real phase. The base 1/rho≈1.43375 is below the Fibonacci growth base of the input family.

## Structural scope

The corridor bit is a seam registration. An exposed end fixes it on a line; a cyclic gluing can hide one alternating `F2` phase. The ordinary linear predecessor can itself lose phase, and the quadratic read can lose more; the two counts separate those mechanisms. This is a finite obstruction/readout theorem, not a conjugacy with a tournament, the Rule 30 unpredictability problem, an absolute-shtuka construction, or a statement about unbounded Gilbreath heights.
