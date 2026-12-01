# Three strands on the area-840 anchors: exact separation and an indistinguishable rank drop

The old [three-strand note](../session334_switching_compass_and_three_strands_20261114/strands/THREE_STRANDS.md) distinguishes summand gap, Fibonacci carry and historical R/K/B. The [Farey operation-packet note](../../../07-reflections/summand-multiplicand-farey-basis-merge-codex-s171.md) distinguishes the additive antidiagonal from the product hyperbola. Here both projections are evaluated on the [area-840 biclique](../triple_15_112_113_20261201/ARITHMETIC.md), with an exact test of what even their shared finite colors cannot recover.

## 1. Additive birth and two different divisor strands

On admitting vertex n, retain labelled strict parent pairs (x,n−x), 1≤x<n−x. Give them gap phase n−2x mod 3. The phases cycle as x increases, and admitting n+6 adds one pair of each phase to the corresponding row profile. The [swap-fixed convention](../../../01-canon/theorems/THM-2422-operation-fibres-summand-closure-and-twin-center-ancestry.md) is needed at an even target, where the equal parents would otherwise insert an extra phase-0 entry.

Mark a parent x of the ordered antidiagonal when x is a proper nontrivial divisor of n; the same mark gives a genuine multiplicative parent pair (x,n/x). This is a map out of the *labelled divisor fibre*, not a graph isomorphism. In the ordered row, the phase is n−2x≡n+x mod 3, so the residue profile of the marked divisors can be computed by multiplying the Euler factors of the divisor set in the multiplicative monoid of residues {0,1,2}, then deleting 1 and n and shifting the index by n. In contrast, the three depth strands follow the 3-free core: n=3^e m, 3∤m, and the strand index is e mod 3. Multiplying by 3 advances that index, multiplying by 27 advances inside a strand. For proper divisors the profile is explicitly
$$
V_n(r)=\tau(m)\,\#\{j:0\le j\le e, j\equiv r\pmod3\}
-\mathbf1_{r=0}-\mathbf1_{r=e\bmod3}.
$$
This is the multiplicative row rule; it does not say that all factor edges split the entire graph into exactly three connected components. Both kinds of profiles are ordered 0,1,2 below.

| New target | Strict additive gap counts | Divisor marks in ordered gap phases | Divisor depth strands | D=F−S−U |
|---|---:|---:|---:|---:|
| 3 | (0,1,0) | (0,0,0) | (0,0,0) | 0 |
| 3363=3·19·59 | (560,561,560) | (3,1,2) | (3,3,0) | −3 |
| 6723=3⁴·83 | (1120,1121,1120) | (7,0,1) | (3,3,2) | +3 |

In the ordered gap column a divisor above n/2 is not folded back. The strict nonunit product fibres have respectively 0, 3 and 4 pairs. Thus the additive strands grow in exact lockstep over the two equal gaps, whereas the new multiplicative witnesses are unequal and the defect changes sign. On the 3-multiplication rail both 3 and 6723 have depth 1 mod 3, while their 3-free cores are 1 and 83. The full factorization, not the rail color, detects the difference.

The [prime-shape correlation](../moore57_area840_coupled_carries_20261201/README.md) is similarly two readings of the same three stages. For distinct odd p,q,r different from 3, the two profiles are D=(0,−2,−4) and (0,0,0), and the square-class ranks are 3 and 2. The exact rank loss is the relation [p]=[p³]. The new-prime move 3p creates a proper divisor in depth strand 1; the p³ move increases the length of an existing exponent chain without creating any 3-depth. In the last stage adjoining 2 to pqr adds a new Boolean axis, while repeating p creates exactly three nonsquarefree proper divisors. The actual anchor triple has rank 3 but a third defect +3, so it is **not** an instance of either shape.

## 2. Fibonacci colors: a complete carry column has only four values here

Use standard [Zeckendorf decompositions](https://arxiv.org/abs/1008.3204), and the repo's [two-coordinate charge](../duck_zeckendorf_20260925.md): b(n)=⌊α(n+1)⌋, α=(3−√5)/2; color c(n)=(n mod 2,b(n) mod 2). The three nonzero colors belong to a four-state space. This is not the historical [three typed units](../reset_20260926_colours.md), nor the mod-3 gap phase. The anchors have b=(1,1284,2568), hence colors (1,1),(1,0),(1,0), despite the independent square classes [3],[3·19·59],[83]. Their successive integer b-jumps differ by one.

For any set of anchors a_i, write s={αz}, r_i={α(a_i+1)}. The inherited pair carry has an exact one-dimensional threshold description across the whole column:
$$
\delta(a_i,z):=b(a_i)+b(z)-b(a_i+z)
=\mathbf1_{s\ge1-\alpha}-\mathbf1_{s\ge1-r_i}.
$$
This follows by taking the common integer part of αz out of both floors. Hence k anchors have at most k+1 distinct carry vectors: the k+1 possible thresholds give at most k+2 intervals and the first and last have the same zero vector. For the three specific anchors the thresholds occur in order 3363, 3, the reference 0, 6723. The resulting vectors in increasing phase are (0,0,0), (0,−1,0), (−1,−1,0), (0,0,1), then (0,0,0) again. No other vector can appear at any integer.

The true leaves 1,2113,9406 have carry columns (0,−1,0),(0,−1,0),(0,0,0). Mod 3 they all sit in strand 1 for a structural reason. All anchors are 0 mod 3, so square-sum leaves can only be 0 or 1 mod 3. The zero option would make every root divisible by 3, impossible since their successive squared differences are 3360, not a multiple of 9. More generally if three integer squares have nonzero constant gap d and the roots share 3-adic content 3^j, then v₃(d)≥2j+1: after division by 3^(2j), a nonzero gap residue mod 3 would cycle the squares through all three classes. This also explains why the strand at a higher scale must be read after accounting for root content.

Retain the tag consisting of n mod 6 (parity and residue), b(n) mod 2, all three exact carries against the fixed original anchors, and the boundary bit b(n)−b(n−1). In the historical extra-unit alphabet with consecutive typed copies 1,1,1, this last bit records whether the canonical representation of n−1 uses the ordinary unit, by the inherited increment rule. The extended fibre consequently has size 3 minus this bit: the anchor fibre sizes are (3,3,2), as are the true leaf fibre sizes. The three true leaves have pairwise different tags. Yet 37,19,28 are respectively the least false leaves with those same tags. In fact each tag recurs infinitely often on arbitrarily large false leaves. Translate z by positive multiples m of 6 with αm arbitrarily close to an even integer. Irrational rotation gives infinitely many such m arbitrarily close to the same side of zero; the finitely many floor values at z−1, z and z+a_i then all change by that common even integer. The tags stay fixed. There are only finitely many true common leaves: the fixed gap factors as the product of the difference and sum of the first two square roots.

## 3. An exact rank-drop counterexample preserving the normalized arithmetic geometry

The AP (3,7803,15603) = (3,3·51²,2·3·51²−3) has exactly the three anchor tags of the original AP, entry by entry, but square-class rank 2 instead of 3. This is already stronger than a pair of equal colors: even membership in an AP and the complete fixed-anchor carry tags do not recover rank.

The stronger version preserves an **actual induced square-sum K₃,₃ and its normalized cross-sums**. Put
$$
s_k+m_k\sqrt{1120}=(126001+3765\sqrt{1120})^k,
\qquad s_k^2-1120m_k^2=1.
$$
Set A'_i=3+i·3360m_k² for i=0,1,2, and L'_j=(L_j+3)m_k²−3 for L_j∈{1,2113,9406}. This takes the usual square dilation and then transfers 3(m_k²−1) from every anchor to every leaf. Consequently A'_i+L'_j=m_k²(A_i+L_j) exactly, so the normalized triangles remain Diophantus's three. Meanwhile A'_1=3s_k² shares the class of A'_0=3.

At k=33 the three A'_i have exactly the same tags as the original three anchors (the carry probes are still against the original anchors). The rank is exactly two, and the same-shore pairs remain nonsquares, so the transported six sites induce K₃,₃. These are finite-exact checks, including the first matching k on this particular Pell rail. The scale root has 177 digits; the recurrence is the compact description. No claim of minimality among other rails is made. This construction identifies what the geometry forgets: square-sum edges only see the cross-sums, while their split into positive anchor and leaf labels can change the anchor square classes. The colored tests do not reconstruct the missing split.

Run `python3 verify.py` for the exact arithmetic and graph replay. No packages are required.
