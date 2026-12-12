# Literal twist queries have a sharp second-digit cost

2026-12-12. [Hadamard's exact branch-jet budget](https://github.com/eliottcassidy2000/math/commit/49b1d07663ae29b5ace4c5ac819dc8d9c8035ad4) gives the state needed by every future twist. This note distinguishes how many **physical group-element twists** can actually recover it from how many mixed-precision digits an abstract integral register needs.

On O=Z_p[ζ_(p^i)] use λ=p^(1−i)Tr, Q=p^(i−1), e=(p−1)Q. A physical query at twist j returns λ(ζ^j z) mod p^b at chosen precision b. Partition all twists into Q residue classes mod Q, p twists in each. Then:
* To recover every physical read modulo p (and hence the first jet), one twist in each class at precision 1 is necessary and sufficient.
* To recover every read modulo p^m, m≥2, one needs and can use **p−1 distinct twists at precision at least m in each class**, even with adaptive query choices or arbitrary lower-precision auxiliary queries. Thus the sharp physical cost is e queries at full precision, not Q full-precision queries supplemented by e−Q coarse physical reads.
* Abstract divided-difference reads do succeed with only Q measurements at precision m and e−Q at precision m−1, attaining the jet's exact digit length Q+(m−1)e. This is a different measurement model.

## Exact block lattice

Put η=ζ^Q. Decompose z=Σ_(r=0)^(Q−1) ζ^r A_r(η), A_r∈Z_p[η]. Relative trace to Z_p[η] is Q times the zero-exponent coefficient; all other residues are killed. Thus the twists in class −r read just A_r, up to a cyclic offset in the p powers of η, via the ordinary trace of Z_p[η]. Write A_r=Σ_(l=0)^(p−2) a_l η^l and set a_(p−1)=0. Its p readings are

    y_t = p a_(-t mod p) − Σ_l a_l.

Consequently their exact lattice is the set of tuples with Σ_t y_t=0 and all y_t congruent mod p. Conversely, subtract the coordinate y at which the missing a_(p−1) occurs and divide each difference by p; the resulting p−1 integral coefficients reproduce the tuple. The Q blocks vary independently.

At m=1 every reading in a block is equal and this value can be nonzero. For m≥2, reading all but one at full precision is sufficient by their zero sum. For necessity, take the zero transcript of any proposed algorithm. If a block leaves two distinct twists without precision m, choose a tuple supported on those two with values +p^(m−1) and −p^(m−1), zero elsewhere. It satisfies the block lattice and matches all queried values, independently of the precision used on the other blocks, yet changes the target. This also proves the adaptive lower bound. When p=2 the two-twist block has one independent coordinate, as expected.

To attain the abstract digit count, in each block keep one y_0 mod p^m and p−2 of the divided differences (y_t−y_0)/p mod p^(m−1). Recover the selected y_t and then the unselected one by the zero sum. These are intrinsic integral measurements, but computing them from ordinary physical twists by subtracting measured values needs full-precision inputs. The gap is Q(p−2) digits. At the second Fourier digit, an order-p branch costs p−1 full physical twists, whereas an order-p² branch contributes its first normalized trace digit and costs p twists at precision one. These are branch-local bounds; they do not assume the joint integral realization fills the independent branch product.
