# The 105 cusp cube and an eight-sheet obstruction at Moore degree 57

November 30, 2026. This note distinguishes eight binary **addresses** from an eight-bit data register. Its graph obstruction concerns particular reciprocal matching charts; there is no conclusion of unrestricted degree-57 nonexistence.

## 1. The hidden register, with an exact 1–5–7 interpretation

For every positive integer n retain the parity vector of the valuations at 3,5,7:

    b(n)=(v_3(n),v_5(n),v_7(n)) mod 2.

This is a homomorphism from multiplication to binary addition. Its eight states have the unique minimal positive representatives d|105; multiplying by 5 toggles the middle coordinate and multiplying by a square preserves the state. Every fibre contains arbitrarily large positive integers, e.g. d times successive squares. Hence this really is a hidden finite quotient of the positives, but it has **three binary address coordinates**, not eight. A separate data register may put one arbitrary bit at each of these eight addresses, using the [independent score-neutral closure switches](../score_neutral_tetrahedral_closure_tapes_20261130/README.md). No claim of a canonical extra eight bits carried by arithmetic is needed.

In the undirected divisor-toggle cube (edges insert **or remove** one prime), the unique Hamilton word from 1 to 7 that starts and ends with the 5-toggle is

    1 → 5 → 15 → 3 → 21 → 105 → 35 → 7.

There are four Hamilton words total from 1 to 7; the replay exhausts them. For uniqueness with these gates, 1→5 and 35→7 are forced. A step 5→35 would exit early; so 5→15 is forced. If 15→105, then 105→21→3 dead-ends; hence 15→3→21→105→35. The directed word gives exact source 1 and sink 7 with the 5-coordinate used at both interfaces. In the ordinary divisor poset a monotone route through 5 to 7 is impossible (5 does not divide 7). Removing a bit, rather than only setting bits, is essential.

## 2. Where Atkin–Lehner makes those bits literal

On squarefree X_0(N), index the cusps C_d by d|N with C_N=∞. Atkin–Lehner w_p toggles p in d; the w_p commute. At N=57 this is the genuine 3/19 square. At N=105 it is the 3/5/7 cube above, and the four pairs across the 5-interface are {1,5}, {3,15}, {7,35}, {21,105}. The cusp-order tensor from the [level-57 note](../prime_collatz_moore_atkin_lehner_20261130/README.md) is

    K_N = ⊗_(p|N) [ p  1 ; 1  p ].

Each character ε gets the eigenvalue ∏(p+ε_p), which kills its degree-zero alternating cusp divisor for ε≠(+,…,+), by the modular unit made from Δ(dz). The 57 square's all-minus eigenvalue is 36; the 105 cube's all-minus eigenvalue is 48. For a vector of eight data values, the four differences across the 5-pairs contain precisely the four Walsh frequencies odd in the 5-coordinate, and the four sums contain the even ones. Keeping only the differences loses the common value on each pair. This identifies what a measurement through 5 can and cannot see, not just a chosen set of labels. See [Elkies' notes on Fricke and Atkin–Lehner](https://people.math.harvard.edu/~elkies/M263.12/index.html).

There is also a genuine five in the **curve**, distinct from this bit label: the classical genus formula gives g(X_0(57))=5. The index is 80, with four cusps, zero elliptic points of order two, and two of order three. At 105 the index is 192, with eight cusps and no elliptic points of either order, so g(X_0(105))=13. These are genera of X_0 itself, not of a Fricke/full-Atkin–Lehner quotient. Compare [Stein's dimension formulas](https://wstein.org/books/modform/modform/dimension_formulas.html). The equality of the numeral 57 with a graph degree does not supply graph symmetry. The common operation is decomposition by characters of a group of commuting exchanges.

## 3. Try the square and cube on a degree-57 root chart

Fix the usual root and its 57 neighbors. Each neighbor has 56 leaf slots. Distinct branches carry a reciprocal perfect matching, with no same-branch leaf edges. Suppose the strips are equivariant for a *common* freely acting binary group G of size q∈{2,4,8} on each branch, with the root and 57 heads fixed. Write the leaves of one branch as [56/q]×G. Each strip is a permutation of the base slots and a group shift that may depend on the input slot. In particular this does not assume a common translation in the seven-slot coordinate for q=8. It covers operational models much richer than uniformly translating all 56 slots.

In the Walsh decomposition of the leaf adjacency, a nontrivial character χ gives a signed symmetric matrix A_χ with dimension d=57·56/q and trace zero. Every vector in this sector sums to zero on each sheet fibre, so the head routes and the all-ones term vanish. Exact Moore closure would therefore give

    A_χ²+A_χ−56I=0.

Its eigenvalues would be 7 and −8; trace zero requires 15m_+=8d. This is impossible in each case: d is 1596,798,399 respectively, none divisible by 15. The q=2 row is [the prior paired-sheet obstruction](../moore_two_sheet_returns_and_collatz_20261129/README.md); q=4 interprets the actual Atkin–Lehner square as a chart model, and q=8 shows that adding the 5-toggle cannot repair it. In fact **every nontrivial signed block has a nonzero defect**. This calculation applies to the named root-fixed models. A separate [recent preprint on involutions](https://arxiv.org/abs/2606.29183) addresses automorphisms of a full Moore graph. Nothing here assumes that an arbitrary candidate admits any of these actions.

### A quantitative consequence: a single square orbit cannot absorb the defect

For the q=8 chart assume triangle-free and assume the unsigned quotient has exact loads: for any pair of base slots in different branches there are exactly eight channels, counting the direct edge and all length-two paths independent of their sheet displacement. This is weaker than exact graph closure. The signed readout at the pair is the Walsh transform of the displacement multiplicities r_g. Its χ-coordinate is Σ_g χ(g)r_g. This is the corresponding off-diagonal entry in A_χ²+A_χ−56I.

No physical square can use the root or a head: this would require a leaf adjacent to two different heads or to two leaves in one other branch. Every physical square therefore uses leaves in four different branches; a repeated branch would retrace an edge of a perfect matching. Thus each physical square orbit has size eight. Suppose there is exactly one orbit. Its two diagonals give exactly two unordered bad base-slot pairs. For each pair, exactly one displacement has two channels, because each choice of two channels yields a square orbit on that diagonal (triangle-free rules out a direct edge sharing a displacement with a two-step route). By the exact unsigned loads, exactly one other displacement is missing. All other base-slot pairs have one of each displacement.

A double at u and hole at v contribute χ(u)−χ(v), detectable only by characters with χ(u+v)=−1. Two bad pairs give at most two independent differences u+v in the 3-dimensional binary group. Some nonzero character is trivial on both, so that entire signed block would have zero defect, contradicting the trace obstruction. Hence under these assumptions there are **at least two physical square orbits, or at least 16 squares**. This lower bound requires exact unsigned loads; it is not a count for arbitrary reciprocal charts. A more general repair ledger does not need the single double–hole hypothesis. At each unordered pair of base slots, transport the multiplicity surplus to the holes, one unit at a time; an amount r_g−1>0 can be split into that many marked differences. Since Σ r_g=q, this is always possible. Any character trivial on all these transport differences has zero defect throughout its block. Thus the differences must span G, for **every choice** of transports. The number of transported units over all pairs is at most Σ binomial(r_g,2), which equals twice the number of physical square orbits (each orbit contributes on its two diagonals). Consequently a rank-k binary group needs at least ceil(k/2) orbits in these exact unsigned, triangle-free charts. It is not enough for edits to move discrepancies inside a proper subgroup.

## 4. What the older appearances of 105 actually contribute

This pass uses the [105 occurrence concordance and mechanism atlas](../105_research_atlas_20261018f.md) for depth rather than counting every lexical hit as a different discovery. Its fixed snapshot had 4,767 text files with a digit-delimited 105. The following sessions give distinct carriers and guardrails:

| Prior branch | Exact inheritance used here |
|---|---|
| [Multiquadratic, heptic, and golden atlas](../105_research_atlas_20261018f.md) | Q(√3,√5,√7) has eight quadratic characters, and its √5-sign pairs the very same four divisor labels. The eight objects/three address bits distinction is already visible there. The genus-0/genus-1 split 35+70 retains a marked cyclic order. |
| [Eight-label matching and seven-port closures](../black_descent_20261020c/105_17.md) | 105=7·15 perfect matchings of eight labels, yet the other 105-set of cubic junctions and wires has a different fixed-point count (15 versus 25 under a transposition). So identical orbit cardinality does not give an equivariant dictionary. This is the guard against freely identifying an Atkin–Lehner module with a Moore one. |
| [Hamming matching atlases](../hamming_matching_atlases_20261018e.md) | The exact split 105=7+42+56 is by numbers of pair-difference directions in eight-label matchings; those directions live in the same binary dimension as the new square-orbit test, but are not Moore leaf slots. |
| [Golden prime clocks](../golden_prime_clocks_20261003.md) | The golden unit has order 80 modulo 105 in its quadratic ring; the cyclotomic polynomial at index 105 is instead a degree-48 object (with coefficients −2), so neither is a binary-cusp clock. |
| [Nested 105 clocks and 125^j](../digit_125_nested_105_20261018q.md) | The corrected 5|35|105 chain already separates successively retained prime coordinates. The parity-address isometry at the positive sources 125^j realizes every finite parity word, without forcing a single Collatz orbit to sample them. The new valuation register likewise states a quotient, not a convergence law. |
| [Guarded residual children](../guarded_children_105_20261018g.md) | Joint CRT information differs from separate marginals; actual positive source and terminal suffix remain required for half-descent certificates. This is the arithmetic parallel to Moore's unsigned-load versus signed-block distinction. |
| [105 boundary and Monster](../monster_105_anchor_boundary_20261129/README.md) | 105=binom(15,2)=7·5·3 gives 15-board pairs or eight-site matchings, not the same action. Four anchors see 50 arcs and leave 55 exterior arcs hidden. The carry (105−100)(105+100)=2^10+1 and Monster 105A centralizer restriction are separate arithmetic and class constraints. |
| [Recent aliquot square](../dyadic29_prime_pentagon_monster_aliquot_20261130/README.md) | The square 11–17–23–47–11 has conserved opposite aliquot sums, even though the source products are not Monster element orders. It shows why a conserved unsigned reading need not encode the actual local transitions. |

The new use of the 105 material is not to match three equal-sized sets. It is to name the coordinates an observation discards, carry them into exact Walsh blocks, and get a checkable obstruction in the chart.

Run node replay.js for the eight addresses, the exact Gray word, cusp tensors and genus values, and the eight-sheet character/double–hole certificate.
