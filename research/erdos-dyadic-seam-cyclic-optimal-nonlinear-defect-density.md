# Exact minimum nonlinear symmetry defect on a cyclic dyadic seam

**PROVED** for the marked binary regular-factor seam. This quantifies an unavoidable error of a set-theoretic section, not a new linear splitting or a construction over Spec Z.

In the [marked model](https://github.com/eliottcassidy2000/math/blob/626a4c5562461d5e6b761dd510b8fcd24ced6563/research/project-zeros-dyadic-seam-index-two-character-and-nonlinear-section.md), remove the anchor and write E for the remaining edges, M=|E| even, W={w∈F₂^E: Σw=0}, J=(1,…,1), Q=W/⟨J⟩. Let g permute E with order 2^r. Call a section s wrong at q if s(gq)≠g s(q); minimize the number of wrong classes for this one generator. Put L=min v₂(l) over edge-cycle lengths l of g, and c_j=Σ_(edge cycles l) gcd(l,2^j).

If M≡2 mod 4, the minimum is zero. If M≡0 mod 4, the exact minimum is
```
sum_{0≤j<L} 2^(c_j−1−j).
```
To convert to the uniform error probability, divide by 2^(M−2). A fixed edge implies L=0, giving zero. Unlike an invariant linear read, this cost is about the orientation of each two-point fiber under one specified generator.

## Count of obstructed fibers at each size

Traverse one orbit of Q of length 2^j. A lift can be propagated along every step except the closing edge, where it returns to either itself or its complement. In the latter case every section has at least one wrong step and the propagated section has exactly one; in the former case it has none. Thus count the quotient orbits with g^(2^j)w=w+J. Any solution has quotient period exactly 2^j: a smaller period would send w to itself or to w+J, and the remaining power is even, hence returns w to itself.

The equation demands alternation along each cycle of g^(2^j) on E. It is solvable iff all these cycles are even (j<L) and M/2 is even, because every alternating assignment has exactly M/2 ones. There are then two choices per cycle, hence 2^c_j lifts; divide by two lifts per quotient point and by 2^j points per orbit. Different j are disjoint by the exact period argument. This also gives an optimal section generator by generator, not one that simultaneously minimizes for a whole noncyclic group.

## Two physical actions on nine flags

Keep one fixed point and eight unmarked vertices. A single 8-cycle on those vertices induces three edge cycles of length 8 and one of length 4. Here M=28, L=2, c_0=4 and c_1=8. The minimum is 8+64=72 wrong classes of 2^26. Two disjoint quarter-turns instead have six edge cycles of length 4 and two of length 2. They give 128 wrong classes of 2^26, all at fixed quotient classes. Thus the shorter vertex clock can be more expensive for a nonlinear observer; the numerator comes from different cycle-level obstructions.

More generally, on 4k unmarked vertices, simultaneous disjoint quarter-turns give k edge cycles of length two and (M−2k)/4 of length four, so c_0=2k². When k is even, the exact failure density is 2^(−6k²+2k+1). When k is odd the smaller complementary representative gives zero failure as above. The comparison to the [prime-power invariant reading ideal](https://github.com/eliottcassidy2000/math/blob/7fc790efc6c99bace5234b2cde1e23f7beabc0a7/research/project-zeros-dyadic-seam-exact-orbit-precision.md) is structural: the first even cycle permits a fiber flip here, while realizability of a shared character matters there. These two tests are not interchangeable.
