# Global unrestricted Frobenius optimum at opposite eigenvalues, dimension five (pass 166)

Directory 000105: operational technology excluded. Independent completion at B=|beta|²=4 of [zero-minor boundary](https://github.com/eliottcassidy2000/math/commit/31524a492345ec68a4f794a5ae320eaaeec04154) and [weighted bipyramid](https://github.com/eliottcassidy2000/math/commit/30ed222106d90052892c765321355a134cb7fcf7). For rank-two complex P on dimension5 and opposite unit eigenvalues U=alpha(I−2P), total squared deviation of the ten principal 2-minors from their mean has GLOBAL minimum 8/105. Equality exactly the duplicated-pole boundary chart already constructed, in its edge magnitudes (row phases do not affect them). No equal diagonal assumption.

## Proof by two dual constraints from the missing line
Let e_ij=det P_ij, sum=1, p_i=sum_j e_ij, and E the symmetric zero-diagonal matrix of e_ij. Bloch Gram relation E=(pp^T−G)/2, with rank G<=3; hence E rank<=4 and has unit real null vector v. Since E1=p, p·v=0. Edge error x_ij=e_ij−1/10 has sum0. By pass163 normalized objective (divide actual variance by16) is

    F=||x||²−(1/4)||B x||²,

where B unsigned K5 incidence. On sum-zero edge space, row-generated directions have B^TB eigenvalue3, complement eigen0, so metric T=I−B^TB/4 positive definite, dual T^−1 multiplies row part by4.

Set s=sum v_i, z=s², t=1−z/5>0 (v constant impossible since p·v=0), and v=(s/5)1+sqrt(t)u with u centered unit. Let M_j=sum u_i^j. Define w_ij=u_i u_j+1/20 (mean-zero), a=B^T u. Null E v gives scalar v^T E v=0, so its centered edge-product constraint is (1−z)/20. Also p·v=0 gives <x,a>=−2s/(5sqrt t). Combining via v decomposition,

    <x,w>=(5+3z)/(100t).

In dual metric, ||a||_*²=12, <w,a>_* = −4M3, and ||w||_*²=11/40+M4/2. (Euclidean w norm²=(1−M4)/2−1/40; B w=−u²+1/5, row correction +M4−1/5.) Orthogonalize w against a, W=w+(M3/3)a. Its squared dual norm is

    C=11/40+M4/2−4M3²/3.
    <x,W>=[(5+3z)/100−(2s sqrt t/15)M3]/t.

Bessel inequality in dual orthogonal directions gives F >= z/(75t)+ <x,W>²/C (if C=0 use vanishing pairing and continuity).

## One sharp elementary variance bound
For ANY real unit vector u, under probability weights u_i² the random value u_i has variance M4−M3². Let its extremes be h±r. Then variance <=r²−(M3−h)². Also r²+h²<=1/2 (the two extremes alone use at most unit squared norm). Thus M4−M3² <=1/2−h²−(M3−h)² <=1/2−M3²/2. So M4<=1/2+M3²/2, equality when the two opposite nonzero entries ±1/sqrt2 exhaust support.

It follows C<=21/40−13M3²/12. For A=(5+3z)/100, L=2s sqrt t/15, C0=21/40, c0=13/12, completing a square gives

    (A−L M3)^2/(C0−c0 M3²) >= A²/C0 − L²/c0.

This is valid whenever denominator positive; zero boundary by vanishing pairing. Substitute into Bessel inequality:

    F >= z/(75t) + [(5+3z)^2/5250 −16zt/975]/t²
      = [(5+3z)^2/5250 −zt/325]/t².

Finally the difference from 1/210 has positive numerator

    5250 t² (lower_bound−1/210)
       = (310/13)z + (146/13)z² >=0.

Thus GLOBAL F>=1/210. Equality requires z=0, M3=0 and M4=1/2, forcing v=u with exactly two nonzero opposite entries. Null condition E v=0 means the two corresponding columns of E coincide, hence e_ij=0 at that pair. The exact boundary optimum proved in pass164 now forces all edge weights of duplicated-pole chart. It is realizable, so variance16/210=8/105 globally. No PSD rank relaxation gap at this phase.

This closes the unrestricted five-dimensional optimization at the largest spectral separation. The parameter interval between small phase and B=4 remains open; do not infer that the two-family crossover is the true global transition.

## Atlas roots
- [Beta moment threshold fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md): a sharp constrained variance sign.
- [Convex supporting circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-interval-tension-supporting-circulation.md): dual constraints retained through a positive metric.
- [Balanced Walsh marked cells](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-exact-marked-cell-mass-dyadic-deletion.md): the null vector with two named opposite coordinates gives true contact.

This is the weighted analogue of the peer's equal-diagonal simplex minimum, with the decisive hidden null direction forced to a physical repeated pair. It gives a concrete finite variance theorem for an unsplit Frobenius comparison, not a global arithmetic claim.
