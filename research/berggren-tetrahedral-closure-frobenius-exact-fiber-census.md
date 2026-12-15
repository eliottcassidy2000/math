# Frobenius parity gives exact fiber counts at every extension of F₅

The [explicit Kummer closure](https://github.com/eliottcassidy2000/math/blob/5f95a1ce88fc1bad2e25780ca81dc319d0d8544e/research/berggren-tetrahedral-five-explicit-kummer-closure.md) makes the tetrahedron geometric at five, but arithmetic Frobenius still distinguishes the two orientation sheets. The distinction has an exact point-count consequence for the four-sheet map, even without evaluating square roots individually.

Write q=5^n. Count only values λ outside the three branch values 0,1,∞. In the table the fiber report is the Frobenius cycle type on the four points, equivalently their factor degrees in the finite-field quartic.

For odd n:
```
type (2,1,1) : (q−3)/2
type (4)     : (q−1)/2
```
No unbranched fiber has one or four rational sheets. For even n the three allowed types and their counts are derived below.

## Derivation and the branch correction

For odd n, the discriminant has fixed nonsquare class 3, so Frobenius is always odd and its only options are (2,1,1) and (4). The branch fibers at 0 and ∞ each have two rational points. At λ=1 the two geometric points are roots of t²+4t+2, of discriminant 3 in F₅, so neither is rational for odd n. The source projective line has q+1 points; subtracting four branch points leaves q−3, proving the odd table.

For even n, arithmetic acts through A₄. The Galois closure is a split conic, with q+1 points. The λ=1 branch has six rational points there, by the split residue calculation in the Kummer proof. The λ=0 and ∞ branches each have four geometric points in the closure. Their unramified decomposition quotient is trivial: inertia is C₃ and the normalizer of a three-cycle in A₄ is just that C₃. Hence all eight points are rational. The unbranched contribution to the Galois closure count is therefore q+1−14=q−13, and each completely split value contributes twelve. For the source cover, all three branch fibers have two rational points; hence its unbranched contribution is q−5. If x,y,z count the three allowed types, then 12x=q−13, 4x+z=q−5, and x+y+z=q−2. Solving gives the even table:
```
type (1,1,1,1) : (q−13)/12
type (2,2)     : (q−1)/4
type (3,1)     : 2(q−1)/3
```
In particular at q=25 the counts are **1,6,16**. The arithmetic sheet can thus be read off from rational fiber counts, not only from the square class in the discriminant. This is a finite-field law for the marked four-port cover, not an assertion about the number of Fermat primes.
