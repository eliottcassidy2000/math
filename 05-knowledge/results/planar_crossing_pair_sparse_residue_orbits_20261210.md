# A complete residue register for equivalence of planar crossings

December 10, 2026. The [straightening theorem](planar_three_branch_unparameterized_exact_straightening_20261210.md) identifies the orbit of the diagonal for odd p. This gives **all** orbits of a third branch, including pairs of nonstraightenable graphs, and also works at p=2. Only formal local maps are involved.

Let \(R=\mathbb Z/p^k\). Keep the two axes and write a third branch as \(y=g(x)=x+\sum_{n\ge2} c_nx^n\). Let
\[
 I_k(g)=\big(c_{p^v-1}\bmod p:\ 1\le v\le k,\ p^v\ge3\big).
\]
For formal determinant-one maps with identity linear part preserving each axis, two such graphs \(g,h\) are equivalent as **sets** exactly when \(I_k(g)=I_k(h)\). In the affirmative case there is a map \((x,g(x))\mapsto (x,h(x))\) with no parameter change. If linear part is unrestricted but the axes are individually marked, replace equality by equality up to a global sign when p is odd; at p=2 there is no change. If swapping the axes is allowed, the only additional identifications come from multiplying the entire register by a square root of −1 when one exists in R.

## Sufficiency: comparing two graphs with x fixed

Use mixed coordinates \(y=z+A(x,z)\), \(X=x+B(x,z)\), \(Y=z\). The form \(\alpha=A\,dx+B\,dz\) must be closed, its coefficients have order at least two, and \(A(x,0)=B(0,z)=0\) preserves the two axes. We need \(A(x,h(x))=g(x)-h(x)\) and \(B(x,h(x))=0\). Pull back along the formal coordinate change \((x,t)\mapsto(x,h(t))\), which takes these to the same conditions on the axes and the condition \((g-h,0)\) on the diagonal. Pullback multiplies the second coefficient by the unit \(h'(t)\), so the prescribed zero stays zero.

Here is the diagonal calculation, including p=2. In weight \(N=n+1\ge3\), the only slots have \(i,j>0\), \(i+j=N\), with coefficients \(a,b\) on \(x^{i-1}t^j\,dx,x^it^{j-1}\,dt\), constrained by \(ja=ib\). If \(N\ne p^v\) for \(v\le k\), choose \(i=p^{\min(k,v_p(N))}<N\). If both indices vanish in R, the sum \(a+b\) is unrestricted. Otherwise their primitive integral pair \((i/p^{v_p(i)},j/p^{v_p(i)})\) has unit sum and is closed, again giving any sum. If \(N=p^v\), \(v\le k\), division of the relation by the common p-content of \(i,j\), strictly less than \(p^v\), forces \(a+b=0\bmod p\) in every slot. The split \(i=p^{v-1}\), \(j=(p-1)p^{v-1}\) gives the integral pair \((1,p-1)\), so all sums in \(pR\) arise. After the radial sum is matched, adding a scalar multiple of
\[
 d\big(x^{N-3}xt(t-x)\big)
\]
changes the diagonal pair by \((-1,1)x^{N-1}\) and leaves tangential restrictions on both axes zero. This gets \((g-h,0)\) coefficient by coefficient. The inverse mixed coordinates exist formally by the identity linear part.

## Necessity: a sparse coefficient does not see a nonlinear parameter change

For any determinant-one equivalence \(F\) preserving or exchanging the axes, put \(\beta=F^*(X\,dY)-x\,dy\). This is closed and has zero pullback on the two axes. Changing coordinates by \(y=g(t)\) preserves both conditions and reads its restriction to the source graph on the diagonal. Thus the mixed-weight argument just given forces \([x^{p^v-1}](\beta|_g/dx)=0\bmod p\) for all register weights.

The following characteristic-p coefficient rule applies to any regular one-form \(f(s)\,ds\) and any parameter \(s=\tau(x)=a x+O(x^2)\), \(a\ne0\):
\[
 [x^{p^v-1}]\big(f(\tau(x))\tau'(x)\big)
   =a^{p^v}[s^{p^v-1}]f(s).
\]
Indeed write the left side as a formal residue with denominator \(x^{p^v}\), then change variable to \(s\). The inverse series \(x=\sigma(s)\) gives
\(\sigma(s)^{-p^v}=a^{p^v}s^{-p^v}+O(1)\) by Frobenius, so the regular form sees only that one pole. Residue substitution itself holds in every characteristic: for each Laurent monomial it is a finite Laurent-polynomial identity with integral coefficients in the substitution jets and the inverse leading coefficient. Over the rationals it follows by differentiating a power for exponents other than −1, and by the leading term of the logarithmic derivative for exponent −1; hence the identity reduces over any field.

On the graph of \(h\), the target primitive is \(s h'(s)\,ds\). Its coefficient at \(p^v-1\) is \(-h_{p^v-1}\bmod p\). Consequently, with \(a\) the leading coefficient of the first coordinate of \(F|_g\), we obtain \(I_k(g)=\bar a\, I_k(h)\), since \(\bar a\in\mathbb F_p\). This tests every coefficient at once even when both graphs have lower resonances.

If the axes are individually preserved, the diagonal linear part and the unit tangent slope imply \(a^2=1\) in R. If the axes are exchanged, the anti-diagonal linear part is \((x,y)\mapsto(a y,a x)\), with \(a^2=-1\). These restrictions are sufficient: apply the appropriate linear map first, and then use the tangent-identity construction, since the transformed graph now has the same register as the target. For axis-union preservation, an automorphism already either preserves or exchanges the two axes: modulo p it permutes them, and restricting \(XY\in(xy)\) to each source axis leaves one coordinate a parameter times a unit, hence a non-zero-divisor there, forcing the other coordinate to vanish.

## Counts and controls

Every register is achieved by a finite sum of the listed monomials. For odd p the number of tangent-identity orbits is \(p^k\); the ordered-axes count with arbitrary linear part is \((p^k+1)/2\). When −1 has a square root and axes are unordered, it is \((p^k+3)/4\): only the zero register is fixed by a nontrivial scalar in the order-four action. At p=2 the number is \(2^{k-1}\) in all three versions; the first available digit is the cubic term at modulus 4, not a condition at modulus 2. For instance \(x+x^3\) cannot go to the diagonal mod 4 by any reparameterization. Over \(\mathbb Z/25\), registers (1,2) and (2,4) are inequivalent with ordered axes, but become equivalent when the axes can be swapped.

The Laurent-residue proof uses no division by 2 and no assumption that earlier coefficients can be straightened. The register classifies single transverse graphs with the two axes; it does not classify banks of several remaining branches or polynomial Jacobian maps.
