# Explicit mixed wild Galois covers of curved Habiro charts

December 10, 2026. The curved cutoff model has explicit *mixed* rational Galois covers of degree p^{r+1}, with a deck group that can have nilpotence class as large as p. Rank r=2 gives a Heisenberg cover whose two abelian characters are one axis class and one transverse class. This is an explicit deck action in two coordinates, rather than a one-variable ramified extension subsequently base-changed or a group supplied only by free pro-p realizability.

## 1. Two rational invariants

Use target coordinates u,t, and write x=u^{-1}, y=t^{-1}, and Y=y^p−y. For r≥1 put W_r=k[y]_{<r} as an additive F_p-vector space. In rational variables put
\[
P_y(X)=\prod_{w\in W_r}(X+w(y)).
\]
Consider the source coordinates \(U=P_y(x)^{-1}\), \(T=Y^{-1}\). On the target act by all transformations of the form \(y\mapsto y+c,\ x\mapsto x+w(y)\), \(c\in\mathbf F_p,\ w\in W_r\). The additive polynomial space W_r is stable under translation y↦y+c. Hence these transformations form the semidirect product W_r by C_p acting by translation (the choice of generator or its inverse is immaterial). They fix U,T: translating x permutes the factors of P_y, and translating y also permutes the space W_r.

The leading exponents of U,T are (p^r,0),(0,p) in u-first lexicographic order. The highest x-degree term of P_y is monic, and all others have smaller x-degree, regardless of their y-degrees. Thus the [mixed-coordinate comparison theorem](fermat_habiro_cone_coordinate_finite_free_etale_jacobian_20261210.md) makes the map finite free of rank p^{r+1} on each fixed cutoff. It is étale: \(\partial Y/\partial y=-1\) and \(\partial P_y/\partial X\) is nonzero, since the linear factors over k(y) are distinct. Passing to the reciprocal variables only multiplies the determinant by units. The deck transformations themselves have unit diagonal in their leading-exponent matrices and are curved automorphisms by the same theorem.

The action on every geometric fiber is free. For c≠0, its y-coordinate shift is a nonzero constant. For c=0 and w≠0, its x-coordinate shift w(y) is a nonzero rational function, hence a unit of the target curved ring. Thus no such transformation fixes any geometric point. Since the group order is the rank of the finite étale map, its action is simply transitive on each geometric fiber and the map is a torsor. Both charts are connected by the coefficient calculation of Artin–Schreier constants, so this is the full deck group.

## 2. Exact Jordan and nilpotence profile

Write r=ap+b with 0≤b<p. Over k the deck module W_r decomposes as
\[
\bigoplus_{i=0}^{a-1} Y^i k[y]_{<p}
\quad\oplus\quad Y^a k[y]_{<b}.
\]
The displayed basis elements have distinct degrees and span all degrees below r; Y is fixed by the shift. On the polynomials of degree <j≤p, the difference operator delta:f(y)↦f(y+1)−f(y) lowers a positive degree m by one with leading coefficient m≠0. Thus each full summand is a single regular block of length p, and the final summand, when b>0, is a single block of length b. The lower central series after the first group term is given by successive images delta W_r, delta²W_r, and so on: translations in W_r commute, and commutation with the outer generator is exactly delta. The deck group has nilpotence class min(r,p), and the rank of its derived elementary abelian subgroup is r−ceil(r/p). In particular r=2 gives U_3(F_p), also in characteristic two (the group of order eight with dihedral relations).

## 3. The two abelian marks of the Heisenberg case

For r=2,
\[
P_y(x)=(x^p-x)^p-Y^{p-1}(x^p-x).
\]
Indeed first multiply over translations by constants to obtain \(x^p-x\), and then over translations by multiples of y to obtain the displayed expression. Set \(z=(x^p-x)/Y\). Then
\[
y^p-y=Y=T^{-1},\qquad
z^p-z= P_y(x)/Y^p = U^{-1}T^p.
\]
A constant translation in x fixes y,z; y↦y+1 translates the first and not the second; x↦x+y translates the second and not the first. These are exactly the two quotient characters of the abelianization. Their classes in the source are linearly independent by the [primitive negative-ray normal form](fermat_habiro_curved_artin_schreier_normal_form_20261210.md): their rays are (0,−1) and (−1,p) in (U,T)-exponents, both primitive and distinct. In particular the second is a genuinely transverse character, not a second pole on the T-axis. This concretely couples the two chart directions without asserting any comparison with the actual normed Habiro chart.
