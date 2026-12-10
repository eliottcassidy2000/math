# Three planar branches defeat the ordinary Cartier lift test

December 10, 2026. The [mixed-characteristic Smith ladder](planar_mixed_characteristic_radial_smith_ladder_20261210.md) tests the existence of some extension of prescribed boundary profiles. The [Weyl center ladder](weyl_completed_shear_center_and_frobenius_lift_ladder_20261210.md) tests a pinned shear without relative boundary conditions. Here we pin a **specific** planar map modulo p and keep the marked lines fixed at every lift. Even ordinary Cartier image zero does not suffice with three lines.

## Exact-form obstruction in the first resonant degree

Let p be prime, let P be a product of r distinct homogeneous line equations over F_p, and use any lifts of those lines over Z_p, with product P̃. Set N=pm with p not dividing m. Take H homogeneous of degree N such that both coefficients of α=dH are divisible by P. The following are equivalent:

1. α has a closed lift modulo p² whose two coefficients are divisible by P̃.
2. There is a degree-m homogeneous K over F_p such that P divides H+K^p.
3. α has a closed lift over Z_p with both coefficients divisible by P̃.

Equivalently, the values of H on the marked directions must lie in the degree-m evaluation image after Frobenius. If v_i is a nonzero vector on the i-th line, the condition is H(v_i)+K(v_i)^p=0 for all i. It does not depend on the choice of v_i.

**Necessity.** From a closed lift A dx+B dy modulo p², take its homogeneous piece of coefficient degree N−1 and set S=xA+yB. Euler's identity and closedness give dS=N(A dx+B dy). Modulo p, S=xH_x+yH_y=0. Write S=pT with T now read modulo p. Because S=P̃U and P is a nonzero polynomial in the domain F_p[x,y], U is also divisible by p, so P divides T. Dividing the differential identity by p gives dT=m dH modulo p. Thus T/m−H is in the kernel of d, namely the p-th powers, with root homogeneous of degree m. This gives (2).

**Sufficiency.** Put J=H+K^p. Each line equation ℓ divides J and each coefficient of dJ=dH. In coordinates ℓ,t the derivative in the ℓ direction of J=ℓJ_1 reduces to J_1 on ℓ=0, so ℓ² divides J. Consequently P² divides J. Lift J/P² arbitrarily over Z_p and multiply by P̃² to obtain J̃. Now dJ̃ is the desired lift to all orders.

In mixed coordinates (x,Y) the determinant-one condition is exactly closedness of A dx+B dY when the maps are y=Y+A, X=x+B. Coefficients of degree N−1≥2 give the needed formal inverse. When they vanish along the marked mixed-coordinate lines, the original map fixes those lines pointwise. Thus the criterion applies to actual pointed formal determinant-one maps, not just the linearization of that condition. Homogeneous projection in the necessity argument means a nonhomogeneous lift cannot bypass the obstruction.

## Three lines suffice and two do not in this lane

For any p≥5 take P=xy(x−y), m=1 and H=x²y^(p−2)+x^(p−2)y². Both derivatives vanish on the axes and on x=y, the latter because the coefficients on either derivative add to p. H takes values 0,0,2 on (1,0),(0,1),(1,1). Canceling the two axial values forces a linear K to be zero, leaving 2 on the diagonal. The pinned formal map exists mod p and has no line-fixing lift mod p². Nevertheless α is exact, so its ordinary Cartier image is zero and α has an unrestricted integral lift. The identity, with the very same branch profiles, also lifts integrally. With at most two lines evaluation in any positive degree is onto, so this exact-form obstruction cannot occur there.

For a rank count, if N≥2r−1 then arbitrary values H(v_i) with dH zero on the lines can be realized. In a coordinate pair t_i,ℓ_i with t_i(v_i)=1, prescribe H≡c_i t_i^N modulo ℓ_i². The degree-N jet map to the r two-dimensional targets is surjective: its kernel is the degree-N multiples of P², giving rank 2r, also when N=2r−1 and the kernel is zero. These first jets have zero derivative along the line because p divides N. It follows that the space of obstruction classes has dimension max(0,r−m−1), since the degree-m evaluation map has rank min(r,m+1), by the same kernel calculation with P instead of P².

The missing register is the branch evaluation of a Cartier-zero primitive modulo evaluations of p-th powers. This concerns formal local maps; it does not establish a polynomial Jacobian or Dixmier claim.
