# A 548-Petersen Gewirtz test and the reciprocity behind one octahedral slot

## 57, 71, and 64 are different readouts

The conjugate pairs 7,9 and 57,71 have arithmetic means 8 and 64. Their squared geometric means are
    7·9=8²−1=63,
    56·72=64²−8²=64·63,
    57·71=64²−7²=56·72+15.
This is the same identity AM²−GM²=(half-gap)²; 15 is the difference of the two squared half-gaps. The two 64-centered pairs are the scaled packet and the packet after moving one unit in from each endpoint, not a claim of equal products. See the [old 56–63–64 Paley decomposition](../f64_56_63_64_paley_and_fibonacci_fano_20261204/README.md) and [golden 56/19 frame work](../eight_tilings_collatz_moore_planar_grammar_20261204/README.md).

There is a distinct reciprocity switch inside 57=3·19. Since 19 and 71 are both 3 mod 4, their two symbols are opposite: (71/19)=−1 and (19/71)=1. To check the first, 71=14 mod 19, 7 is a square and 2 is a nonsquare mod 19. The factors (71/3)=−1 and (3/71)=+1 absorb the difference, so the two Jacobi readings (71/57) and (57/71) are both +1. Moving from 19 to 57 changes the reciprocity relation, not the existence of a Moore graph or a Paley field of size 57.

## The one-summand image is governed by a character, not by the size alone

For O(x)=(2x³+x)/3 and p>3 prime, write I(p) for its image size. Off-diagonal collisions lie on the conic 2(x²+xy+y²)=−1, with p−(−3/p) affine points. If d is the number of its diagonal points, the d two-point fibers are precisely the critical values; the diagonal-free collision count is d+6n_3, where n_3 counts three-point fibers. Together with n_0=d+2n_3, this gives
    I(p)=(2p+(−3/p))/3.
The character (−3/p) is +1 or −1 according as p is 1 or 2 mod 3. Every nonempty fiber has a simple root (there is no triple root). Thus I(p^e)=p^(e−1)I(p). At powers of 2 and 3 the branch O(3x)=18x³+x is bijective; CRT multiplies the image sizes (use O(3x) for a common index parametrization). This is the [previous local cubic count](../pollock_sparse_scale_primes_20261204/README.md) applied to new paired moduli and the [49–55–294 repair](../pollock_49_55_294_box_and_ports_20261204/README.md).

The exact outputs, independently checked by enumeration, are:
    modulus      5   7  23  49  55  57  63  64  71  294
    image        3   5  15  35  21  39  45  64  47  210
Hence 63 versus 64 means 18 missing classes versus none; one unit of modulus changes the arithmetic structure. At 57 a single slot gives 3·13=39; at 71 it gives 47. More generally, if p is prime 1 mod 3 and q=3p+14 is prime, I(q)=I(3p)+8. At 23 the 8 missed classes are ±{5,9,10,11}, while the 15 hit classes have eleven singleton and four triple fibers. Thus the old 3+5+15 decomposition has the exact interpretation I(5)+I(7)+I(23)=23. Indeed this is the unique prime p>3 with I(5)+I(7)+I(p)=p, since p=24+(−3/p). The decomposition equates counts at different moduli; it does not canonically split the eight mod-23 holes into a subgroup of three and one of five. Nor is it the same as the old [23-path seed](../chanpak_55_105_golden_20261110/README.md) or a global Pollock bound.

## The 56-slot Gewirtz palette cannot repeat its cheapest branch-pair split

Assume the natural 56-hyperoval Gewirtz palette for all branch matchings at a single root, including correlations. Keep the [trace and incidence table](../moore_pentagon_overlap_gewirtz_trace_20261204/README.md). For a branch pair ij normalize the direct matching. Let n=n_ij be the number of type-exchanging routes among the 55 indirect routes (the normalized identity is preserving). Let k=k_ij count the 2-cycles across its returns, so k counts rooted Petersens using this branch pair. The trace on the 20-dimensional point module gives
    n+a−2b=35,      n≡1 (mod 3),
where a counts nonidentity collineation routes of trace 0 and b counts correlations of trace −2. The table shows at least two 2-cycles per a-route and at least one per b-route. Hence k≥1 always. If n≤34, k≥2(35−n); if n≥37, k≥ceil((n−35)/2). In particular, k=1 requires n=37, and k=2 with n≠37 requires n=34. If n≠37 is odd then k≥4. The locally cheapest split of the 56 routes is therefore 19 preserving and 37 exchanging, counting the identity.

For all 57 branches at once, let S be the symmetric zero-diagonal sign matrix of their direct contacts (±1 according as type is preserved/exchanged). For i≠j, the number of negative triangular sign products through ij is n_ij, so
    (S²)_ij=(55−2n_ij)S_ij.
Put E=S²+19S−56I. The diagonal is zero, and an off-diagonal entry is nonzero exactly where n differs from 37. Call a vertex active if its row in E is nonzero, and write h for the active count. The two roots of t²+19t−56 are irrational because the discriminant is 585. On the rational invariant space ker E they occur with equal multiplicities; the sum of their squares is 473. Since tr(S²)=3192 and 7·473>3192, dim ker E≤12 and rank E≥45. The rank is odd because the kernel dimension is even. If h<57, a row of S at an inactive vertex, restricted to the active columns, lies in the kernel of E restricted to active columns (use SE=ES). It is nonzero since all off-diagonal signs are ±1. Therefore rank E≤h−1, so h≥46 even allowing h=57.

Charge each deviating pair its extra Petersen count k−1. Each active vertex of deviation degree at least two sees charge at least two. If its degree is one, its sole deviation has odd n, because Σ_j n_ij is even (it counts each negative triangle through i twice), and the other 55 values are 37. Such a vertex sees charge at least three. Thus the total over deviating pairs is at least h≥46. To have exactly 46 would require h=46, every active vertex of degree two, and every deviation of charge one. Deviations would all be n=34, so the active block of E is 6 times a signed union of cycles. An odd cycle has invertible signed adjacency (only the two full cycle permutations contribute to its determinant); an even cycle has even rank by its equal-size bipartition. Therefore the whole active block on 46 sites has even rank, contradicting odd rank of E. The extra charge is at least 47, and in fact at least 48, since Σ_ij k_ij is a multiple of three (each rooted Petersen is counted on its three branch pairs). Thus one such root must be in at least
    (1596+48)/3 = 548 Petersen copies.
If every root uses this palette, the global bound is 3250·548/10=178100. These replace 532 and 172900 for the scoped model. They are not assertions that the palette is forced, that such a graph exists, or that this number of Petersens is impossible. The real trace obstruction is separate from the earlier ternary nilpotence of S−I. [Gewirtz model](https://aeb.win.tue.nl/graphs/Sims-Gewirtz.html) · [Moore existence status and automorphism constraints](https://arxiv.org/abs/2606.29183).
