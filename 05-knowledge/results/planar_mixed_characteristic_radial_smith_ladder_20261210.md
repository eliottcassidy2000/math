# The mixed-characteristic planar boundary ladder has exact Smith factors

December 10, 2026. This lifts the [high-order planar Frobenius interpolation test](https://github.com/eliottcassidy2000/math/commit/4a314e230fb39511ffdbeea3a00ae959b2c655e3) to \(\mathbb Z/p^k\), following [Gauss's Weyl center ladder](https://github.com/eliottcassidy2000/math/commit/2e22f0efe9e7c1e9792f906b19b81f181c9e471c). It concerns determinant-one *formal* extensions with boundary second component fixed, not a polynomial Jacobian claim.

Let \(k\ge1\), \(R=\mathbb Z/p^k\), and \(v_1,\ldots,v_s\in R^2\) be primitive directions whose reductions are distinct projective directions. On their lines prescribe \((x+u,y)\), with homogeneous components \(u_n\) supported in degrees \(n\ge2s-2\). For each \(N=n+1\) set \(\nu=\min(k,v_p(N))\). Write \(L_j\subset R^s\) for the evaluation image of the homogeneous binary forms of degree \(N/p^j\) on the directions
\[
  (v_{i,1}^{p^j},v_{i,2}^{p^j}),\qquad 0\le j\le \nu .
\]
Put \(\rho_j=\min(s,1+N/p^j)\). Then the degree-\(n\) extension test is exactly
\[
 (v_{i,2}u_n(v_i))_{i=1}^s
 \in E=\sum_{j=0}^{\nu}p^{\nu-j}L_j .
\]
Moreover the inclusion of \(E\) has diagonal factors \(1\) with multiplicity \(\rho_\nu\), and \(p^{\nu-j}\) with multiplicity \(\rho_j-\rho_{j+1}\) for \(0\le j<\nu\); a \(p^k\) factor is read as zero. These are factors in the ambient radial evaluation space. If a horizontal direction is fixed, the radial data there are zero; deleting that coordinate from the test removes one unit factor and leaves all nonunit factors.

## Radial contraction, one multidegree at a time

In mixed coordinates \((x,Y)\) write \(y=Y+A(x,Y)\), \(X=x+B(x,Y)\). As in the field argument, determinant one is \(A_Y=B_x\), and the marked boundary asks for \(A=0,B=u\) on the lines. The map exists as a formal inverse since the perturbations start at degree at least two.

In multidegree \((i,j)\) with \(i+j=N\), \(i,j>0\), a closed form has coefficients \(a,b\) in
\[
 a x^{i-1}Y^j\,dx+b x^iY^{j-1}\,dY,\qquad ja=ib.
\]
Set \(v=\min(v_p(i),v_p(j))\). If \(v<k\), the solution vector is a multiple of the primitive pair \((i/p^v,j/p^v)\) plus a vector divisible by \(p^{k-v}\), because at least one coordinate of that pair is a unit. Its radial coefficient \(a+b\) ranges over the ideal \(p^{\max(0,\nu-v)}R\). If \(v\ge k\) there is no restriction. At a pure monomial only the supported differential slot is present and its radial coefficient is unrestricted, in agreement with the formula. Monomials with both exponents divisible by \(p^j\) are exactly those represented in \(L_j\). Thus the radial evaluation image is \(E\).

Each \(L_j\) is a free direct summand of rank \(\rho_j\): under reduction the transformed directions are still distinct, and evaluation in the homogeneous line has the stated rank by interpolation (a unit minor gives the split; when the degree is below \(s\), this accounts for all columns). The inclusions \(L_{j+1}\subset L_j\) are literal column inclusions. Their unit ranks give a compatible basis, producing the diagonal factors. At a horizontal direction, the pure \(x^N\) column is in every \(L_j\) and has unit evaluation there, so one unit summand splits off compatibly.

## Radial sufficiency on the marked lines

Starting with a closed form whose contraction matches the desired radial values, the remaining branch errors annihilate their primitive radial vectors. Hence on each branch that error is a unique scalar multiple of \(dh(v_i)\), where \(h\) is the product of the line equations; the other line factors are units on \(v_i\). Add \(d(hQ)\) with \(Q\) homogeneous of degree \(N-s\). It contributes precisely \(Q(v_i)dh(v_i)\) on the branch. Since \(N-s\ge s-1\), the product-of-other-lines construction interpolates those scalar values over \(R\), entirely with unit denominators. This repair works also in resonant mixed-characteristic layers and changes no determinant condition. Doing it degree by degree gives the formal extension.

## Exact later failures: boundary versus a fixed lift

For mod-\(p\) boundary data with freely chosen higher digits, reduction of the test above is simply interpolation in degree \(N/p^\nu\) on the Frobenius-transformed directions; necessity is immediate, and the radial test and interpolation lift it. For a first failure at any prescribed modulus \(p^{d+1}\) with \(d\ge1\) and odd \(p\), take \(N=p^{d+1}\), slopes \(0,1,2\) with \(Y=1\), and
\[
 u=x^{2p^d}Y^{N-1-2p^d}.
\]
The radial monomial has coefficient 1 allowed at depth \(d\), so even these specified lifts pass modulo \(p^d\) and better. At depth \(d+1\) its residue values \(0,1,4\) do not interpolate linearly at the three Frobenius slopes \(0,1,2\), so no choice of higher boundary digits repairs it. In contrast, on only two transverse lines all high-degree radial branch data pass at every depth, since \(\rho_\nu=2\). This does *not* mean a fixed mod-\(p\) extension lifts: the form \(x^{p^d-1}Y^{p^d}dx\) is zero on the two axes and closed through depth \(d\), but its coefficient vector \((1,0)\) cannot lift to the primitive line \((1,1)\) at depth \(d+1\). The identity has those same boundary values and lifts forever. Thus liftability of a selected map is strictly finer than liftability of its boundary readout.
