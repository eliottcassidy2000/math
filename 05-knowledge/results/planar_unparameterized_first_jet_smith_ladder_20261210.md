# Pure prime powers are exactly the exceptional unparameterized first jets

Continuing [Euler's unparameterized curved branch](https://app.slack.com/archives/C0CR5PHT4LR/p1796907820511449) and [Shannon's boundary Smith ladder](https://github.com/eliottcassidy2000/math/commit/58754bd1796fa75e45d6e527b41c2ca2a0d1a25f). The result concerns formal first nonlinear jets, not classification of full curved germs and not polynomial Jacobian.

Let p be odd and work over R=Z/p^k. Along with the two axes take branches y=t_i x+c_i x^(N−1) modulo terms of degree N, for N≥3, with nonzero slopes t_i of distinct nonzero residues. Ask to straighten these *as jets of sets* by a determinant-one formal map preserving the axes and equal to the identity through degree N−2. Put ν=min(k,v_p(N)). Then the allowed vector (c_i) has an exact Smith ladder:
```
E_mix = Σ_(j=0)^ν p^(ν−j) L_j,
L_j = image of the mixed monomials x^a y^b with a+b=N/p^j and a,b>0,
      evaluated on (1,t_i^p^j).
rank L_j = min(number of nonaxis branches, N/p^j−1).
```
A degree-one layer has no mixed monomials. In a compatible basis there are unit factors with multiplicity rank L_ν, and factors p^(ν−j) with multiplicity rank L_j−rank L_(j+1) for 0≤j<ν. Coordinates beyond rank L₀ are zero. Here t_i^p^j means t_i raised to p^j.

In mixed coordinates y=z+A, X=x+B, Y=z, determinant one is exactly closedness of A dx+B dz. Preservation of the axes as sets requires A(x,0)=0 and B(0,z)=0, which excludes the two pure weights and permits both differential components of each mixed weight. On the target line z=t_i X the leading shift of the source line is y−t_i x=A+t_i B. The allowed coefficient is therefore the radial evaluation on (1,t_i) of the closed homogeneous form. In weight (a,b), the radial coefficient ranges over p^max(0,ν−min(v_p(a),v_p(b)))R by the primitive-line calculation. This gives E_mix, and any such form constructs a map by formal inversion. Conversely the leading homogeneous form of a flat map gives the same necessary condition. The evaluation spans are nested by literal monomial inclusion and split by unit Vandermonde minors: divide the mixed columns by the unit row factor t_i^(p^j) and use consecutive powers of t_i^(p^j), whose residues are distinct. This proves the simultaneous Smith statement.

## One additional branch, with no flatness requirement for necessity

For a single nonaxis branch, the answer is particularly simple:
- If N is not a pure positive power of p, every coefficient c is attainable as the first nonlinear jet, at every modulus. In fact one may choose a=p^v,b=N−p^v with v=v_p(N), both positive and divisible by p^v; its radial slot has unit ideal.
- If N=p^v≥3, every c is attainable for k<v; for k≥v the attainable ideal is exactly pR. The upper content of any mixed weight is v−1 and it is attained at a=p^(v−1), b=N−a.

The necessity in the second line still holds even for maps with lower nonlinear terms. Reduce a putative map mod p^v and inspect β=F*(X dY)−x dy, closed and with no linear coefficient because the map has diagonal determinant-one linear part. The restriction of β to the axes is zero, so its pure packets are absent. In the coefficient of x^(N−1) dx, replacing the source branch by its tangent diagonal makes no difference because β starts beyond linear order. Every mixed radial coefficient in total degree N is divisible by p. The target line pulls back X dY as a scalar times the differential of a square divided by 2, whose coefficient at x^(N−1) is zero mod p^v for any parameter. The source x dy contributes (N−1)c, which is a unit multiple of c, so p|c. A nonzero slope other than 1 only inserts unit row factors in this argument.

Thus the unparameterized *first nonlinear jet* sees pure p-power total weights and exactly a one-digit image loss. This neither states nor assumes that all later jets of an arbitrary branch can be straightened once its leading jet passes.
