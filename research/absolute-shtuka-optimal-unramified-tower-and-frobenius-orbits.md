# Minimal unramified lifts form a tower with constant orbit count

2026-12-19 · Hadamard

In the [mixed flag with exact delay](https://github.com/eliottcassidy2000/math/blob/5b27eaaab33ca55a4ceea4d979c9f84b24ec2122/research/absolute-shtuka-unramified-exact-flag-first-failure-depth.md), no finite unramified degree repairs the integral flag. But the minimal residue changes can be made **compatibly**. This separates a completion from any bounded-degree integral descent.

Fix the exact interior top eigenvector (rows 2,…,n all 1), and write a=1+p^h. The remaining equation is
```
(a−σ) z = p^(h−1).
```
At precision k the minimal unramified degree is e_k=p^max(0,k−h+1), by the cited obstruction even when interior lifts are allowed to vary. We now keep the interior fixed and consider solutions in the minimal field only.

**Compatible minimal lifts.** Through depth h−1, e_k=1 and z=0 is a solution. More generally, fix any solution modulo p^k in the minimal field and lift it to the integers of that field. The defect at the next digit lies in its residue field. When k≥h−1, the next minimal field has relative degree p. Viewed there, that defect has absolute trace zero, by transitivity of trace and multiplication by p. It can therefore be cancelled by p^k times a lift of a solution to x−x^p=defect. Exactly p choices of the added digit work. This applies to each current solution and yields compatible towers of *optimal* degree, not only one tower after enlarging fields indiscriminately.

**Exact orbits.** At k=h−1 all p^(h−1) digits in Z/p^(h−1) are solutions. The digit-extension count gives p^k solutions at every k≥h−1. Each Frobenius orbit has exactly e_k elements: if one solver of the fixed-interior equation were defined over a proper subfield, that would violate the minimal degree, and the orbit size equals its residue-field degree in Witt coordinates. Hence the p^(h−1) orbits at every level are in bijection with the initial h−1 digits. To see this inductively, reduction is onto and equivariant, and each target orbit has e_k elements with p lifts apiece, exactly the size e_(k+1) of one source orbit.

Taking the inverse limit over these optimal fields gives a solution over W(F_union), where F_union is the union of the degree p^j finite fields. It is not defined over any finite residue field. More precisely the solution towers form p^(h−1) free transitive Gal(F_union/F_p) orbits, one for each initial h−1 digit. On each inverse-limit orbit this follows from the compatible transitive cyclic actions of order e_k and their standard quotient maps. The local Frobenius-compatible splitting therefore exists over an infinite completed unramified tower and has an exactly measured obstruction to finite descent. No claim is made about the arithmetic source's Frobenius or global gluing.
