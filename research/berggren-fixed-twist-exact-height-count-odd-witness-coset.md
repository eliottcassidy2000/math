# A pointed Berggren twist has an exact odd-witness height lattice

The [fixed −3 return theorem](https://github.com/eliottcassidy2000/math/blob/a377b2d454360da168bc397b128f21812c4750fc/research/berggren-minus-three-orientation-rank-one-and-tree-sparsity.md) bounds counts by Berggren depth. The [uniform canonical height comparison](https://github.com/eliottcassidy2000/math/blob/033f845f150fbcc08ed90326aca29e1030700b5c/research/berggren-twist-rank-witness-exact-canonical-height.md) permits an exact count by *witness height*, and an asymptotic with a regulator constant by *logarithmic parent height*. Keep one rationally soluble squarefree negative twist −D fixed; do not vary its Mordell–Weil lattice when taking the limit.

Let r be the rank of its Jacobian (E_D:y²=x(x+D)(x+5D)), and Reg the determinant of the canonical height pairing on a free basis (so its quadratic form is the canonical height). Choose any rational point as origin on the torsor, and write the double-cover involution as P↦A−P. The marked witness ([P−ιP]) then ranges over exactly the coset (2E_D(\mathbf Q)-A). The free part of A is **nonzero modulo two**.

For (B\ge0), the exact number of distinct rational parent parameters whose witness has canonical height ≤B is **twice** the number of vectors of squared norm ≤B in the corresponding free lattice coset (2\mathbf Z^r-\bar A). In rank one, with regulator R₀ equal to the height of a generator, this becomes
```
4 · floor((floor(sqrt(B/R₀)) + 1)/2).
```
The logarithmic parent count for r≥1 has the asymptotic
```
2^(1−r/2) Vol(unit Euclidean r-ball) · H^(r/2) / sqrt(Reg)
       + O_D(H^((r−1)/2)+1).
```
Here we count all rational projective t, not just t>1, and no tree-depth asymptotic is asserted.

## Why the factor is two, rather than a generic degree bound

The only rational torsion on E_D is its four two-torsion points. Indeed it injects after untwisting into torsion of the base (E) over a quadratic field. [Hadamard's two good reductions](https://github.com/eliottcassidy2000/math/blob/3aeb9a44464bbd5c5f1c5e73951bc9eaebcc8a99/research/berggren-squarefree-orientation-twists-two-classes-positive-rank.md) at 3 and 11 exclude all odd torsion. A two-torsion point at x=0 cannot be halved since D and 5D cannot both be squares; the other roots each have a negative difference from 0. This excludes order four.

Furthermore none of the four involutions (ι+T) for (T∈E_D[2]) has a rational fixed point. [The explicit projective substitutions](https://github.com/eliottcassidy2000/math/blob/4f76817e1fe18510d57488005b3ae19ac086e488/research/gauss-berggren-prime-twist-rank-one-equivalence.md) use only the quartic and the nonsquare classes 2,−1,2, so this argument applies unchanged to composite D. The remaining involution (ι) would require a rational branch root, which the irreducible quartic excludes. In particular if the free class of A were even, write A=2P+T; then P would be a fixed point of (ι+T), a contradiction. This also proves that every soluble twist has positive rank.

Thus the witness coset contains no zero and has a single fixed torsion component. Each free vector in it has exactly four rational preimages P, by the two-torsion kernel of doubling. Passing to t identifies exactly P and ιP, both rational and distinct, whose two witnesses are opposite. Hence counting all signed free vectors gives exactly twice as many parent parameters, proving the formula and the rank-one count.

## Transfer to logarithmic height and finite marked cylinders

The covolume of the witness lattice is (2^r\sqrt{Reg}) in the Euclidean coordinate for the canonical pairing. A fixed translated ellipsoid has its volume divided by covolume as leading lattice-point count, with boundary error O_D((B^{(r-1)/2}+1)). Insert B=2H+O(1) using the uniform height comparison. This gives the displayed logarithmic-height constant. In rank one, if G is a generator and Q₀ is the chosen origin, every rational point is Q₀+kG+T. The free coefficient of A is odd, so the canonical witnesses nearest to zero have free coordinate ±1, and the least canonical witness height is **exactly** R₀.

One can restrict the rank-one asymptotic to any finite set of projective residue cylinders and a real slope interval. The preimages of the local cylinders are clopen in compact local elliptic groups, hence invariant under some open subgroup in each. Their restriction to the orbit of G is a union of residue classes of k modulo a fixed period, separately for each torsion label. Within one residue class, the real orbit is equidistributed in the appropriate component, by irrational rotation on the real elliptic circle (enlarge the period by two if needed). Multiply the progression frequencies by the Haar lengths of the accepted real arcs, then divide the resulting point count by two for the involution. This gives the actual leading constant on that marked rank-one orbit; it is not the uniform proportion over all Berggren words. A nonempty open neighborhood of a witnessed admissible parent has positive constant.

This uses three separate earlier constraints: [the single marked determinant-height comparison](https://github.com/eliottcassidy2000/math/blob/513cdf1a48cb2f0288b80c6214c89943bfd2e416/research/marked-global-frame-height-covering-radius-and-identical-local-smith.md), [the mixed-character perfect-height slots](https://github.com/eliottcassidy2000/math/blob/3a15be00894c450ca915c4671cb5f8ac3d7686af/research/marked-last-column-perfect-height-classification-cyclic-radix.md), and [the four named geometric port involutions](https://github.com/eliottcassidy2000/math/blob/e0236d32d9b4a9067b0e0355857d8ee9ed4731b2/research/berggren-farey-four-port-fermat-spine-platonic-curvature.md). No height bound on an arbitrary unpointed locally soluble twist is inferred.

## A uniform gap in the primitive lifts of a rank-one twist

Let D grow through pointed rank-one twists and write (Q(m,n)=D b^2) at a primitive parameter, b positive. Positive definiteness of Q and the uniform witness-height comparison give
```
height(witness) = (1/2) log D + log b + O(1),
R₀ ≥ (1/2) log D − O(1).
```
The second inequality uses the four parameters in the minimum canonical shell just proved. All constants here are independent of D. If any primitive parent represents D itself (b=1), then also (R₀≤(1/2)\log D+O(1)); for sufficiently large D its witness **must** be in the first, generator shell. In particular, among rank-one twists sufficiently large D has at most four projective primitive representations by the quartic with square factor one. Every parent outside the first shell (whether or not a squarefree representative is known) has odd multiplier of absolute value at least three, so `b ≫ D^4` and max(|m|,|n|) ≫ D^(9/4), uniformly. The first shell's named parent height and the next shell's height can therefore differ by a genuine power, not just a finite congruence offset. This also applies to the prime twists of the rank-one criterion when they are soluble.
