# The nine-clock has five ternary critical generators, not six

Correction to the [late-sign width note](https://github.com/eliottcassidy2000/math/blob/c47c7d62ffbdb13bebe0ca55d7b6f9037256788c/research/gilbreath-wheel-integral-width45-and-late-shared-sign55.md), which correctly computes the full Laplacian rank 9 modulo 3 but counts its free direction as a torsion generator. This does not affect its width or rail arguments.

For the switch graph KG(6,2), let H be symbol-to-pair incidence (6×15), A the disjointness adjacency, and L=6I−A. Then A=J−HᵀH+I. Modulo 3, a vector x is in the kernel exactly when
```
x=Hᵀw−t·1,      w=Hx,      t=sum x.
```
Here sum w=2t. Conversely every w in F₃^6 gives such an x by putting t=(sum w)/2: H Hᵀ=4I+J and H1=5·1 imply Hx=w, and summing x gives t. Hence the full mod-3 kernel has dimension 6, or rank 9. By integer row and column sum operations, the *full* Laplacian is equivalent to its reduced Laplacian plus one zero row and column. There are therefore **five** nontrivial ternary Smith slots, not six.

The Laplacian spectrum is 0 once, 5 nine times, 9 five times, so the critical group has order 3^9·5^8. On the integral sum-zero lattice, L(14I−L)=45I; hence its torsion exponent divides 45. With five ternary slots the only possible exponents are 1,2,2,2,2. The 5-part is elementary of size 5^8. In particular
```
K(KG(6,2)) = (Z/3) ⊕ (Z/9)^4 ⊕ (Z/5)^8.
```
The 3/4 multiplier on this group has kernel 3^5 on its first step and 3^9 on its second, while it is a unit on the 5-part. This comparison concerns the graph critical group, not the rank-45 CRT contrast lattice, a cuspidal subgroup, or the signed mod-21 rail test.

Independent check: direct local elimination on a reduced Laplacian gave nine exponent-zero slots, one exponent-one slot and four exponent-two slots at 3; at 5 it gave six exponent-zero slots and eight exponent-one slots.
