# A sharp scope test for solid symmetry in the seven-octahedron problem

Let O(n)=(2n³+n)/3, n≥0. Think of a seven-slot octahedral sum whose symmetry permits at most three index orbits, so indices are constant on each orbit. Even allowing **every** three-orbit multiplicity pattern, this cannot prove octahedral Pollock. In the progression

    N ≡ 1021671 (mod 1616615),

more than 2% of its positive integers asymptotically have no seven-slot representation with at most three distinct indices (zero counts if used). On the other hand each of the possible three-orbit patterns represents every residue modulo every modulus, with positive indices. Thus local parity can give exactly the same winner in every finite residue test while the integral symmetry restriction fails on a positive-density progression. This does not rule out unrestricted seven-term representations.

## Local check

The four multiplicity patterns, up to order, are (5,1,1), (4,2,1), (3,3,1), (3,2,2). For p≥5, at least two weights are units. The established [cubic value-set calculation](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/pollock-moore-two-step-local-coverage-and-pell-diamonds.md) gives |O(F_p)|=(2p+χ_p(−3))/3>p/2, and every value has a nonsingular preimage. Scaling by a unit preserves both properties. Two of the weighted value sets therefore cover the whole field by addition; then Hensel lifts. At p=2 one odd-weight slot suffices since O is bijective on the dyadic residues; at p=3 one weight prime to 3 suffices on the rail O(3x)=18x³+x. Combine indices by CRT, and take positive representatives using their periods. For example the tetrahedral cyclic three-port analogy with two cycles and a hub gives the (3,3,1) pattern; the proof below even allows every group with at most three orbits, not just this one.

## Archimedean size with exact local density factors

For a fixed ordered weight vector w, the number of nonnegative ordered triples with Σ w_j O(x_j)≤X and output in a fixed residue r mod M is

    X·Vol(w)·(# admissible triples mod M)/M³ + o(X),
    Vol(w)=(3/2) Γ(4/3)^3 /(w₁w₂w₃)^(1/3).

To see this, scale each coordinate by X^(1/3) and use lattice Riemann sums in each fixed congruence class. The limiting body is Σ (2/3)w_j u_j³≤1. Substituting the three cubed, weighted coordinates gives the displayed volume by the simplex beta integral. The lower-order linear terms disappear after scaling; the boundary has measure zero. For repeated weights divide by the factorial of the multiplicity of each equal weight: the exceptional diagonal contains O(X^(2/3)) triples, and swapping two indices of the same weight cannot give a different output. Terms with fewer than three distinct indices also contribute O(X^(2/3)). Different triples producing the same integer only decrease the coverage bound.

Here M=5·7·11·13·17·19. In the following table r_p is the desired target residue and each column is the exact number of ordered solutions over F_p for its weight pattern:

    p    r_p     511    421    331    322
    5     1       20     20     30     20
    7     0       45     55     45     45
    11    2      110    121    110    132
    13    1      161    148    162    148
    17    5      272    255    255    289
    19    3      350    316    360    354

Replay each entry with three loops x,y,z=0,…,p−1, computing 3O(x)=2x³+x. CRT gives r=1021671. Relative to the X/M positive targets, each column's contribution is its volume divided by the equal-weight factorial, times the product of the corresponding table entries divided by p². A rigorous upper bound on their sum is 0.977: log-convexity gives Γ(4/3)^3≤Γ(3/2)^2=π/4, use π<22/7, and bound the four denominators (including equal-weight factorials) from below by 3.4, 2, 4.16, 4.56 respectively. Substitution of the exact rational factors then gives a number less than 0.977. So at least 2.3% in the limiting lower-density sense cannot be covered by these patterns.

An elementary smaller witness that does not rely on counting padded zero as an index: 72=44+19+6+1+1+1, but any representation with at most seven terms needs four distinct **positive** values. The available positive values are 1,6,19,44. Without 44, at most two 19s permit at most 68, while three 19s leave 15 for four slots using only 1 and 6, impossible. With 44, the remainder 28 must use 1,6,19: using 19 leaves 9, not obtainable with just one of 1 or 6 in the remaining slots; without 19, even four 6s leave four 1s, exceeding the budget. Shorter or zero terms cannot help.

## Scope

The [two-rail Moore volume law](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/pollock-moore-two-rail-octahedral-balls-and-first-deficit.md) makes the solid/graph relation exact, but volume here is a constraint, not a free source of independent summands. The [cubic lattice parity laws](https://github.com/eliottcassidy2000/math/blob/62b8a5545b174ef91b54e47098e79a9c761b9727/research/weil-cubic-parity-voronoi-petersen-and-tournament-deletion.md) distinguish invariant sites from invertible operations; the [old mixed-pair result](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/weil-pollock-mixed-two-summand-congruence-cutoff.md) is the analogous local/global separation without the three-orbit restriction. The natural next target is a construction that **breaks** the orbit equality while retaining a quantitative positive height bound, not a higher-precision test of the same fixed patterns.
