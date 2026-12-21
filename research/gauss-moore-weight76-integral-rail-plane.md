# Weight-76 modulo three forces an integral plane with a five-seam

Conditional on a degree-57 Moore graph and equality in [Lagrange's 76-site bound](https://github.com/eliottcassidy2000/math/blob/ac5b19ea0da6fc6f6c85122d917279b68651bb8a/research/lagrange-moore-odd-prime-eigenleg-support-76-77.md). No equality example is known. This calculation extends the archive's [half-rail norm split and lattice-seam distinction](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/05-knowledge/results/absolute_dyadic_completion_moore_half_rails_20261209.md) at an odd prime rather than asserting this obstruction is dyadic.

The equality diagram has shores S_+,S_- of size 38, matched internally. Let z be +1 and -1 on those shores and zero elsewhere. Let t be +1 and -1 on the respective outside triple-neighbor classes, zero elsewhere. Each triple class has 228 labels: the triples decompose K38 minus its matching. Equivalently, append one new label to each shore and fill the 19 triples consisting of that label and a matching edge. Each augmented leg is an STS(39), and the cross-pair labels form a 38 by 38 grid.

Adjacency on the integral span of z and t is forced:
    Az = z+3t,    At=18z-2t.
The first equation is immediate from the equality diagram. The second follows by applying A^2+A=56I+J to z, whose sum is zero. In particular the full ambient orthogonal eigenlegs on this plane are the primitive vectors
    u=3z+t  (+7),     v=2z-t  (-8).
Their squared norms are 15||z||^2 and 10||z||^2; indeed z and t have disjoint support and ||t||^2=6||z||^2. They give the literal Pythagorean identity ||u||^2+||v||^2=||5z||^2. Because z and t have disjoint nonempty supports and coefficients +-1, their lattice is saturated in the ambient integer lattice. The index of the two primitive eigenlines together is exactly five (the determinant in the z,t basis has absolute value 5). Thus the orthogonal projections u/5 and v/5 of z have an unavoidable denominator 5. They are already 2-adically integral: this is not the old two-adic carry. Modulo five, the primitive legs meet in the same nonzero line (u=-v) although the real legs are orthogonal. This gives an exact 532-label modular overlap (76+456).

There is also an exact *in-plane* precision stop for the original mod-three read. Since
    (A+8I)(az+bt) = 3(a+2b)u,
its Smith form on this saturated plane has nonzero factor 3. Any in-plane lift of z mod 3 has a=1 mod 3 and b=0 mod 3, so it cannot pass the same test modulo 9. This last assertion is only about lifts remaining in the plane; it does not exclude ambient corrections and does not rule out weight-76 equality.
