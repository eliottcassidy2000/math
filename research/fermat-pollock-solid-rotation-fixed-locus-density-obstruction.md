# Pollock: a common solid rotation sees every residue and still misses most targets

19 December 2026. This extends the [common cubic parity dictionary](https://github.com/eliottcassidy2000/math/blob/a22ffcddeb590264a94224df822f3f070b1b88c5/research/fermat-cubic-parity-petersen-metagraph-cut-cycle.md), using the [all-moduli two-term theorem](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/pollock-two-term-modular-coverage-and-exact-cutoffs.md). It rules out a fixed-point shortcut, not the unrestricted Pollock conjectures.

Let F(x)=(x³−x)/6 for x≥1 (shifted tetrahedral indices) and O(x)=(2x³+x)/3 for x≥0. The OEE companion is the genuine coordinate rotation. Its fixed lattice has x=y=z. The FCC even-sum restriction then forces that common coordinate even, while BCC is already automatic on the diagonal. This gives two precise tests:

    T-fixed = {3F(a)+F(b)+F(c): a even, a,b,c≥1};
    O-fixed = {3O(a)+3O(b)+O(c): a,b,c≥0}.

The first is a single rotated triplet on the shared parity lattice plus two freely chosen slots. The second asks both triplets to be fixed, a product of two rotations with one free slot; we do not impose any extra parity condition there, so it gives an upper bound for any more restrictive version.

## Both fixed loci hit every congruence

For T-fixed at every odd modulus, use a=0 locally and the all-moduli F+F theorem. At powers of two use a=c=0 locally and b=2u: F(2u)=(4u³−u)/3 is a 2-adic isometry onto Z₂, since its difference quotient at u,v is (4(u²+uv+v²)−1)/3, odd. Thus all dyadic targets occur even within this parity constraint.

For O-fixed at each prime p≠3, use c=0 locally and scale the O+O theorem by the unit 3. At 3 use a=b=0 and c=3u: O(3u)=18u³+u has difference quotient a 3-adic unit, so represents every residue at every power. CRT combines the coordinate prescriptions. Because the polynomials are integer-valued with denominators dividing 6, it suffices to preserve each index modulo p^(h+v_p(6)) for a target modulus p^h. Choose positive representatives after CRT (and retain even a for T-fixed). The local index zero is just a residue choice, not a claimed positive tetrahedral summand with index zero.

## But they miss a positive proportion of integers

For three cubic coordinates with leading coefficients A,B,C>0 the ordered nonnegative lattice triple count under the height bound X is

    Gamma(4/3)^3 X / (ABC)^(1/3) + O(X^(2/3)).

The volume follows by x_i -> A_i x_i³/X in the positive cubic body and the Dirichlet integral. The lattice remainder follows from unit boxes and a constant-coordinate enlargement of the body: the boundary slab has volume O(X^(2/3)) because all axis extents are O(X^(1/3)), and monotonicity bounds the volume increase for each coordinate translation by that translation times the projected box area. The lower-order terms of F and O can also be bounded by coordinate shifts of one, via (x−1)³/6≤F(x)≤x³/6 and 2x³/3≤O(x)≤2(x+1)³/3. The even-a sublattice gives the factor 1/2 by the same box proof. Repeated equal indices contribute only O(X^(2/3)).

For T-fixed, divide the ordered count by 2 for exchanging b,c and again by 2 for a even. Its upper density is at most

    6 Gamma(4/3)^3 / (4 * cube_root(3)) = 0.7405857044...

For O-fixed divide by 2 for exchanging a,b. Its upper density is at most

    3 Gamma(4/3)^3 / (4 * 3^(2/3)) = 0.2567467239...

These are upper bounds, not assertions that different weighted triples give different sums. Both are rigorously below 1 without decimals: log-convexity of Gamma gives Gamma(4/3)^3≤Gamma(3/2)^2=π/4. Therefore at least about 25.9% of targets miss the first fixed locus in lower asymptotic density, and at least about 74.3% miss the second, although every finite modulus passes.

## The consequence for a symmetry proof

Rotate the three even-index shifted tetrahedral slots and leave the remaining two alone. Every nonfixed ordered representation in this restricted bank belongs to an orbit of size three. For seven octahedra, let independent copies of C3 rotate the two triplets: nonfixed orbits have size three or nine. In either case the total ordered count is congruent modulo 3 to the fixed count. Thus a proof seeking nonzero counts modulo 3 from these particular actions cannot cover the positive-density sets just excluded. This does not rule out representations in free orbits or the general conjectures. A useful next proof step must construct free orbits or control the actual height, rather than certify additional parity windows.

Context: [the two-rail Moore model gives octahedral volume plus a marked linear correction](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/pollock-moore-two-rail-octahedral-balls-and-first-deficit.md). A sharp volume count counts *representations*, not an interval of distinct outputs.
