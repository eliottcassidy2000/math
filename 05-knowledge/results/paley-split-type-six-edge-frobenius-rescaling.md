# Two triangles recover Paley split type at characteristic spacing

The [bounded-offset blind spot](https://github.com/eliottcassidy2000/translations/blob/9dbc4aef455ce0e52754ca54c7dc9200299a2e61/dirichlet-grh/paley-orbit-polygons-split-blindness.md) shows that a fixed finite bank of short even loops cannot read the eigenline type in all large characteristics. Its characteristic-spaced repair uses one jump of length p and p one-step traversals. There is instead a constant-size repair: **six edge signs**, on two triangles, with offsets reaching 2p. This is a comparison of observation cost, not of the largest offset.

Let q=p^f be 3 mod 4, A the quadratic-character switching frame on P^1(F_q), and g a semisimple projective transformation in PSL2(F_q) of order greater than two. Write T(u,v,w)=A_uv A_vw A_wu. Start with any moving point x and x_j=g^j x. Then
```
T(x_0,x_1,x_2) T(x_0,x_p,x_(2p)) = chi(tr(G)^2−4),
```
where G is any determinant-one lift. The right side is +1 for split and −1 for nonsplit. Each triangle has three distinct vertices since the order of a semisimple action is prime to p (and a moving projective point has the full orbit length). The triangles may overlap; no division by a possibly zero sign is needed.

## Proof by comparing gap scales

Put D=det(v,Gv), and take temporary representatives G^j v. Moving means D≠0. If the distinct eigenvalues of G are lambda,lambda^(-1), write
```
U_(r−1) = (lambda^r−lambda^(−r))/(lambda−lambda^(-1)).
```
This is in F_q and det(v,G^r v)=D U_(r−1). Characteristic p gives, for every r,
```
U_(pr−1) = (lambda−lambda^(-1))^(p−1) U_(r−1)^p
          = (tr(G)^2−4)^((p−1)/2) U_(r−1)^p.
```
The same relation holds for negative gaps. Taking quadratic signs therefore multiplies each oriented edge sign by chi(tr(G)^2−4) when the temporal gap is rescaled by p: the pth power does not change the sign, and (p−1)/2 is odd. Products on a triangle cancel all choices of representatives and retain exactly one factor of the discriminant sign. Comparing the two triangles proves the formula.

More generally, any odd closed orbit polygon and its p-rescaled partner recover the same bit whenever their edge gaps are nonzero in the projective orbit. Every even polygon loses this bit under the same rescaling. This explains why simply rescaling the four-point observer does not work. In a prime field one could also detect the type by comparing x_p to x_1 and x_(−1); the two-triangle formula applies unchanged to arbitrary odd extension degree, with spacing p rather than q.

This result concerns eigenline type over one finite field. It does not determine whether a rational prime splits completely in a number field, nor give an analytic error bound.