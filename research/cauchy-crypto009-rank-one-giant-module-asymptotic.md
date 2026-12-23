# All-order rare rank-one tournament asymptotics and the giant module

Ordered cycle 50/223 · directory 000009, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9, manifest only. Independent pure enumerative mathematics. Uses the proved odd-carousel substitution classification 9594c2d3a9d041771471ce6100196787567cc366. The peer robust-coloring entropy work (41bd0e57eb445dd2f012338f42370a49a84b7c77) found an extensive entropy penalty in towers; here a specific homology condition instead has a *linear* exponent penalty and forces a giant module.

Let a_n=A000568(n), A(x)=Σ_{j≥1}a_j x^j, L(x)=Σ_{j≥1}2^{j(j−1)/2}x^j/j!. Define b_s=[x^s]A²/(1−A²), d_s=s![x^s]L²/(1−L²). Denote rank-one transitive-complex unlabeled and labeled counts by r_n,l_n.

## Exact strict-majority module law

For every s≥2 and n>2s, the counts with the largest child of size n−s are precisely

r_{n,s}=b_s a_{n−s},
l_{n,s}=C(n,s)d_s 2^{(n−s)(n−s−1)/2}.

The unique giant child breaks all nontrivial quotient rotations, and the remaining even number of nonempty children form an ordered list clockwise from it. Every such list and every giant tournament yields a unique class by intrinsic module reconstruction. The labeled rule first chooses the s other labels and uses the EGF for an ordered list of even length. No automorphism weighting remains at the outer quotient, regardless of the internal giant's automorphisms.

Initial coefficients:
s=2,...,12,
b_s=1, 2, 6, 16, 51, 202, 1261, 15672, 402968, 19920168, 1828690941,
d_s=2, 12, 112, 1440, 26288, 765408, 43178368, 5364856320, 1438405993472, 791392753907712, 874655001448164352.

## Full fixed-order asymptotic expansion

For every fixed h≥2 as n→∞,

r_n=Σ_{s=2}^h b_s a_{n−s} + O_h(a_{n−h−1}),
l_n=Σ_{s=2}^h C(n,s)d_s 2^{C(n−s,2)} + O_h(n^{h+1}2^{C(n−h−1,2)}).

Both remainders have the sharp first omitted term: apply the expansion with h+1, using b_{h+1},d_{h+1}>0. In particular r_n=a_{n−2}+2a_{n−3}+6a_{n−4}+O(a_{n−5}); l_n=n(n−1)2^{C(n−2,2)}+2(n)_3 2^{C(n−3,2)}+(14/3)(n)_4 2^{C(n−4,2)}+O(n^5 2^{C(n−5,2)}).

Proof of uniform remainder: first, Burnside gives a_m∼2^{C(m,2)}/m!. A permutation with any even cycle fixes no tournament. For an odd-cycle permutation moving t vertices, every unordered edge touching the moved set has orbit size ≥3 (an unordered pair cannot be fixed if either endpoint moves, since odd cycles cannot swap endpoints). Thus the relative fix count is at most 2^{-2/3(C(t,2)+t(m−t))}≤2^{-t(m−1)/3}. There are at most m^t such permutations; summing the resulting geometric series over t≥3 tends to zero. In particular the asymptotic comparison is bounded above and below by absolute positive constants uniformly in m≥1.

Put u=h+1. For u≤s<n/2, b_s≤2^s 2^{C(s,2)} since ordered compositions number ≤2^s and the sum of internal pair counts is ≤C(s,2). Hence r_{n,s}≤C 2^s 2^{C(n,2)−s(n−s)}/(n−s)!. Divide by 2^{C(n−u,2)}/(n−u)!; up to the constant 2^u 2^{C(u,2)}, the ratio is bounded by (2n)^{s−u}2^{−(s−u)(n−s−u)}. For fixed u and s≤n/2 this decays geometrically in s−u with ratio ≤2n·2^{−n/2+u}. The sum is O_u(1). For labels use d_s≤s!2^s2^{C(s,2)} and C(n,s)s!≤n^s; the identical geometric argument gives the stated labeled remainder.

If no child exceeds n/2, their sizes j_i obey Σ j_i²≤n²/2, so Σ C(j_i,2)≤n²/4−n/2. There are at most 2^n compositions, and at most n! label assignments per composition. The resulting 2^{n+n²/4−n/2} and n! times it are negligible compared respectively to a_{n−u} and n^u2^{C(n−u,2)} for fixed u. This covers the entire omitted population.

## Consequences

Uniform random labeled tournament has rank-one probability asymptotic to n(n−1)2^{−2n+3}. Uniform random unlabelled tournament has the SAME asymptotic, since a_{n−2}/a_n∼n(n−1)2^{−2n+3}. Conditional on rank one, the probability of exactly one giant child of size n−2 and two singletons tends to 1 in either model; conditional on that outer shape the giant is uniform in the corresponding tournament model. The homology entropy cost is consequently 2n−2log₂ n−3+o(1) bits. The first omitted depth distribution is quantitatively accessible at every fixed s. This explains why rank-one topology cannot be used as a generic approximation of all tournament classes, while still leaving a large recursively structured family.

## Checks and crosswalk

Computed b_s,d_s through s=12 by repeated ordinary/EGF convolution of the nonempty tournament series. Comparison with exact rank-one totals from n=3,...,14 gave nonnegative complementary counts after summing all strict-majority children; e.g. at n=7 labeled complementary count 33,200 and unlabeled 11; at n=14 labeled 6,558,654,738,155,520 and unlabeled 116,255. These are the no-majority remainder, not the full rank-one counts.

Three historical roots:
* March 22 S187 metagraph edge approximation and fiber correction (9d3b95a4f04ff384e030926877fa1314b01b5a53): its logged Burnside bug motivates the explicit moved-edge orbit bound rather than a heuristic correction.
* March 23 S20co seven-vertex black giant component and degree diameter anomaly (740d786f434de134c2b84859e4c7595a5a412b7e): a giant component in the metagraph differs from the intrinsic giant child here; both expose a rare residual family, not an identification of graphs.
* September 26 S7 Collatz landing multiplicity and strip entropy (a810b9bb4bd2cde7d4dbdac5d82619a6122337aa): the separation of residual-size entropy and giant-cell mass is exact in this combinatorial model. It does not establish Collatz descent.

The abstract-structures cross-topic marked-register index cautions that quotient symmetry and named information are distinct. Here unique majority child canonically marks the entire outer cycle. No open Erdős conjecture or Chan–Pak result is claimed.
