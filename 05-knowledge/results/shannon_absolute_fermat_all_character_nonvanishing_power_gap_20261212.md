# The finite-place transverse lattice still has an all-character nonvanishing power gap

This is an explicit archimedean test of the [exact Fermat jet and coordinate formulas](shannon_absolute_fermat_transverse_jet_and_frobenius_obstruction_20261212.md). In the depth-preserving lattice below, the determinant scale is too small for nonvanishing in **any** fiber character, not just in the pullback of sections from the base line. Thus a proof through these lattices needs a genuinely new slope input or a different finite-place norm.

Let l≥5 be fixed, C:U^l+V^l=W^l, and d=l m. Take a=k,b=k+1,c=2k+1 with k≡1 mod l, and x=a/c. These are pairwise coprime and l divides none of them. At each prime v dividing abc put E_v=v(abc). At all l cusps of the bank met by x (U=0 for a, V=0 for b, W=0 for c), use radius p^(−E_v/l) and impose Gauss valuation ≥m E_v. Keep the standard integral lattice elsewhere, including at l. Call the resulting global coefficient lattice L. Rational radius exponents are legitimate on the Gauss norms: the previous coefficient proof applies unchanged with real weights and integer ceilings. Equivalently the rational radii become integral after tame extension. Every geometric point of the fiber over x lies in the checked bank at v, because its own local parameter has norm exactly the radius; the coordinate used as frame has maximal norm there.

The standard archimedean norm is the supremum over C(C) of |f(U,V,W)|/max(|U|,|V|,|W|)^d.

## All-character lower bound

Suppose f in L does not vanish identically on the full geometric fiber. On the fiber with W=1, reduce it using U^l=x and V^l=1−x to
```
f = Σ_(0≤i,j<l; i+j≤d) alpha_(i,j) · U^i V^j,   alpha_(i,j)∈Q.
```
Pick a nonzero coefficient. For fixed roots u,v, its value alpha_(i,j)u^i v^j is the corresponding Fourier average among the l² values of f on (zeta^s u,zeta^t v). This holds even when the rational point has fewer than l² conjugates, since the entire geometric fiber is being tested.

Write M_p=max(1,|x|_p^(1/l),|1−x|_p^(1/l)). At each tame place the average has no denominator cost and yields
```
|alpha_(i,j) u^i v^j|_p ≤ M_p^d p^(−m E_p)
```
with E_p=0 at all unmarked tame places. At l, integrality of the coefficients gives the same inequality with E_l=0 and the extra multiplier l² from the Fourier denominator. At infinity M_infty=1 and the modulus of the average is at most the sup norm. The product over all places of |alpha_(i,j)|·|x|^(i/l)·|1−x|^(j/l) is exactly one, by three rational product formulas. Finally the product of M_p^d is c^m. It follows that every such nonvanishing section satisfies
```
||f||_infty ≥ l^(−2) (abc)^m/c^m = l^(−2)(ab)^m.
```
This is sharp up to the fixed factor l²: the section (ab W^l)^m is integral, at the a and b banks its coefficient supplies the required valuation, and at the c bank the power of W supplies it. Its norm is (ab)^m since W attains the maximum on the real fiber, and it is nonzero there.

## The determinant falls short by a true power

At any marked place the transverse index formula, now with just one positive threshold, gives the exact length
```
Σ_(s=0)^(m E_p−1) [ B(d) − B(floor(l s/E_p)) ].
```
The dimensions B(t)=h^0(C,O(t)) increase by at most l at each step. Bounding each term by l(d−floor(l s/E_p)) and summing shows this length is at most E_p(l² m²/2 + (l+l²/2)m). Also B(d)=l² m+1−g for d=l m, m≥1, since d>l−3. Consequently the coefficient-lattice determinant radius (index to the power 1/B(d)) is at most (abc)^(m/2+C_l), with C_l independent of m,k. This remains the same up to a factor depending only on l,m in any fixed archimedean coefficient norm equivalent to the given sup norm.

As k grows at fixed l,m, the determinant radius is O_(l,m)(c^(3m/2+3C_l)), while the least nonvanishing section is of order c^(2m). Taking m>6C_l gives a power gap. Thus changing which fiber character is retained, making the determinant accounting exact, and using the entire tame cusp bank at each place are not enough on this actual marked family.

This obstruction is for **full-depth** thresholds tied to the boundary multiplicity. Truncating them to prime support changes the lattice, and the proof does not rule out a slope estimate on such a changed lattice with a new mechanism to recover the lost contact information. Nor does it rule out an ordered adelic comparison that is not scalar homogeneous interpolation. Separately, the unmarked global Frobenius correspondence of the preceding checkpoint annihilates H^1; these are two independent losses.
