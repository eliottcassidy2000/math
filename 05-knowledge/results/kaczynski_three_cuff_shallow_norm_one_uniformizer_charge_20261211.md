# The three-cuff kernel stops growing, but its unit-coboundary charge survives

For the [ramified three-cuff polynomial](kaczynski_ramified_polynomial_cuff_cokernel_20261211.md)
write \(K_a=\mathbb Q_3(\zeta_{3^a})\), \(T=\sigma_{-2}\), and
\[
 C_a(x)=x\,T(x)\,T^2(x),\qquad x\in O_{K_a}^\times .
\]
The \(\ell\)-adically deep Smith formula gives a growing number of finite
precision obstructions. The exact kernel on all units instead stabilizes,
including its shallow directions.

## Exact stabilization

For every \(a\ge 2\), inside the tower,
\[
 \ker C_a=\ker(N_{K_2/K_1}:K_2^\times\longrightarrow K_1^\times).
\]
Indeed \(T(C_a(x))/C_a(x)=T^3(x)/x\). Thus any exact kernel element
belongs to the fixed field of \(T^3\), which is \(K_2\) because
\(T\) generates the order-\(3^{a-1}\) group over \(K_1\). On \(K_2\)
the same product is the full relative norm; a norm-one element has
valuation zero. At \(a=1\) the kernel is \(\mu_3\) by direct cubing.
At every \(a\ge2\) the torsion of the kernel is exactly \(\mu_3\):
on \(\mu_9\) the norm raises to \(1-2+4=3\), and the prime-to-3 roots
of unity in \(K_2\) have order dividing two and inject under cubing.
The non-torsion principal-unit kernel has 3-adic rank four by log at
a deep enough level (degree six minus degree two).

## The remaining marking datum

Put \(W=\ker C_2\) and let
\(B=\{u/T(u):u\in O_{K_2}^\times\}\). There is a canonical exact sequence
\[
  1\longrightarrow B\longrightarrow W
    \xrightarrow{\ \delta\ }\mathbb Z/3\longrightarrow0,\qquad
  \delta(y/T(y))=v_{K_2}(y)\bmod 3
\]
where the valuation of a uniformizer is one.
Cyclic Hilbert 90 supplies \(y\in K_2^\times\); two choices differ
by \(K_1^\times\), whose valuations are precisely \(3\mathbb Z\).
This proves well-definedness and identifies the kernel; taking
\(y=1-\zeta_9\) proves surjectivity. The class
\((1-\zeta_9)/(1-\zeta_9^{-2})\) is therefore a norm-one **unit**
with nonzero uniformizer charge. Conversely the root-of-unity mark
\(\zeta_3=\zeta_9/T(\zeta_9)\) belongs to \(B\). The shallow quotient
is not supplied by the root-of-unity mark, and is exactly the missing
choice if one insists that a comparison be made by a *unit*
coboundary in the fixed level \(K_2/K_1\).

In general the same argument for \(C_d(x)=\prod_{i=0}^{d-1}T^i(x)\)
in a cyclic local extension of order \(m\) first restricts kernel
elements to the fixed field of \(T^d\). On that field \(C_d\) is
the \(d/\gcd(d,m)\)-th power of the relative norm, so if \(d\mid m\)
the exact kernel is the norm-one group of the degree-\(d\) subextension.
Inside that restricted norm-one group the quotient by unit
coboundaries is \(\mathbb Z/e\), with \(e\) the relative ramification
index, by the same valuation calculation. These are finite local
comparison statements; they do not supply a height bound.
