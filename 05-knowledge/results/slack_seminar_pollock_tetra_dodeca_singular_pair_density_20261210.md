# Mixed binary Platonic sums: the tetrahedral–dodecahedral exceptional line

December 10, 2026. This extends [the all-moduli pair theorem](gauss_pollock_exact_all_moduli_platonic_pair_basis_20261210.md) from existence to representation counts at good primes. It does not assert a bounded nonnegative integer representation.

Center the polynomials as f(x)=ax³+cx and g(y)=by³+dy, and subtract their constant shifts from the target t. At primes p>3 where abcd is a unit, the binary equation f(x)+g(y)=t is geometrically irreducible except precisely when t=0 and a/c³=b/d³ in the residue field. Indeed any reducible projective cubic has a line, and the line is neither infinity nor vertical nor horizontal because the two leading cubic coefficients are nonzero. Write y=ux+v. Matching the x³, x², x, and constant terms gives a+bu³=0, v=0, c+du=0 and t=0 successively. Conversely those equations exhibit the line, and the remaining quadratic is a nonsingular conic (c≠0 and p>3).

Off that matched locus the number of affine solutions is p+O(sqrt(p)), with absolute error at most 2sqrt(p)+5: use the genus-one bound in the smooth case and the genus-zero normalization in the geometrically irreducible singular case. There are at most four affine singular inputs (both derivatives vanish), and at most three points at infinity. In particular the smooth part of the local density is 1+O(p^(-1/2)) uniformly off the matched locus and has exact smooth lifting.

For tetrahedral, octahedral, icosahedral, and dodecahedral inputs the four invariants a/c³ are respectively −36, 18, 540, −36. Thus, away from the finite primes dividing their pairwise nonzero differences and the coefficient denominators or numerators, the tetrahedral–dodecahedral pair is the unique *distinct-family* match. In fact its relation is integral:
    D(m) = −T(−3m).
The mixed sum can be written as a divided difference of the same cubic in two affine coordinates. This is why the modular mixed pair has the same exceptional zero-target locus as a same-family difference.

## Exact finite p-power law at a genuinely matched prime

Assume exact matching a/c³=b/d³ over Z_p (all coefficients units), set y=−(c/d)z, and write the actual equation as
    (x−z) [a(x²+xz+z²)+c] = t.
Let chi be the quadratic character of −3 and let d0 count roots of 3ax²+c=0 modulo p. For t divisible by p, the mod-p special fiber is the union of an affine line with p points and a conic with p−chi points. Their intersection has d0 points. Exactly those are singular, so there are 2p−chi−2d0 smooth solutions. Near each intersection the two factors form analytic coordinates: the Jacobian determinant is a unit because the root is nonzero and p>3. Each factor is in pZ_p there. With
    N_k(t) = p^(−k) # {(x,z) mod p^k : (x−z)[a(x²+xz+z²)+c] = t},
the exact law for t≡0 mod p is
    N_k(t) = 2 − (chi+2d0)/p + d0 B_k(v_p(t)),
    B_k(v) = (v−1)(1−1/p) if 1≤v<k,
             k−1−(k−2)/p if v≥k.
Indeed smooth residues lift in p^(k−1) ways. In a singular chart count pairs of elements of pZ/p^k with product t. For v<k the two factors' valuations range over 1,...,v−1 for the first factor, each contributing (1−1/p)p^k possibilities; for v≥k, count the full zero-product fiber by the valuation of the first factor and subtract the two unit-axis contributions. This also works for k=1, when a singular residue contributes 1/p.

In particular the density right on t=0 grows linearly with resolution k at a split intersection prime, not just by the factor two suggested by the mod-p density. For the tetrahedron–dodecahedron pair the split condition is that 3 is a square modulo p. The doubled regular term and the singular linear term are distinct. Neither implies that positive integer points fill the real height window.

## The 29 seam splits one digit later

[Euler's finite-prime comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796933988628779) identifies 29 as the only good prime above five that matches two distinct rational shapes that are not already matched over Q. At the octahedral–icosahedral pair, the depressed target is t=N−4/27. Choose critical inputs alpha and beta in Z_29 with
    alpha²=−1/6, alpha≡13 mod 29;
    beta²=−1/45, beta≡3 mod 29.
The two intersecting points of the reduced line and conic lift separately to critical values plus and minus tau, where tau=(2alpha+beta)/9. Indeed beta+2alpha vanishes modulo 29, and
    (beta+2alpha)(beta−2alpha)=29/45
with the second factor a unit. Thus v_29(tau)=1, and more explicitly tau≡696 mod 841 (alpha≡303, beta≡612). The two singular centers differ already over the second digit, where their centered residues are 696 and 145.

In each residue chart around a critical pair, use the Taylor identities
    f(alpha+u)−f(alpha)=3a alpha·u²[1+u/(3alpha)],
    g(beta+v)−g(beta)=3b beta·v²[1+v/(3beta)].
The bracketed factors have analytic unit square roots on 29Z_29; absorbing them gives invertible coordinates. The resulting binary quadratic splits into independent linear forms over Z_29 because its mod-29 tangent cone splits (the line and conic intersect transversely). The two product charts therefore give the *exact* shifted law
    N_k(t)=55/29+B_k(v_29(t−tau))+B_k(v_29(t+tau))
for t≡0 mod 29 and k≥1, with B_k from above. In particular the centered target t=0 has density 55/29 at all k≥2, not growing with k. The growing densities have moved into the two separate second-digit classes. On any fixed rational target the valuation is finite: the nonzero critical values plus and minus tau are purely imaginary in the corresponding complex embedding and so are not rational. The large local density can still be engineered to any finite depth by choosing the integer target in a suitable residue class.
