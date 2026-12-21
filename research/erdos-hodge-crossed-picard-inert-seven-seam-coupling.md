# Inert residue seams can share a global seven-bit

The [dyadic and ternary norm ladders](https://github.com/eliottcassidy2000/abstract-structures/blob/f06b10b1bb0510410729591d6aca5114dac0c881/abstract-concepts/mumford-crossed-picard-dyadic-and-ternary-norm-ladders.md) are independent when the singleton cubic coordinate can adjust one without touching the other. Here three comparisons use the *same* pair of cubic coordinates. Their local unit maps can each be onto, yet their joint seven-primary image has rank one, or rank two for a different field.

Keep the [full conductor-seven or conductor-nine crossed order](https://github.com/eliottcassidy2000/math/blob/12dd625eaeec08ac28ccb7a0bef7bc459a18340b/research/nemenyi-hodge-crossed-order-picard-conductors-seven-and-nine.md) at its original bad primes, including the original congruence at 2. Impose the additional conditions \(u_s\equiv u_c\) on the two cubic coordinates at 11 and 23. These are abstract extra local congruences, not claims about a global probe slope or a geometry.

| Field | \(7\)-primary Picard with seams at \(2,11\) | With seams at \(2,11,23\) |
|---|---:|---:|
| \(F_7=\mathbf Q(\zeta_7)^+\) | \(C_7\) | \(C_7^2\) |
| \(F_9=\mathbf Q(\zeta_9)^+\) | trivial | \(C_7\) |

In \(F_7\) the *full* Picard group with all three seams and unchanged dyadic depth is \(C_7^2\times C_{110}\).

## The joint seven-primary map

All three primes are inert in both fields and \(v_7(p^3-1)=1\). Thus each local ratio gives a cyclic factor of order seven. No other local factor at the original bad primes contributes at seven, and the ambient product of maximal orders has trivial Picard group in both examples. The conductor-square unit–Pic sequence therefore computes the seven-primary Picard group as the cokernel of the global unit map to these elementary abelian residue factors.

On these three factors the two cubic units enter only through their ratio, a single global unit. Modulo torsion and seventh powers this global unit module has dimension two over \(\mathbf F_7\). Let \(\sigma=\operatorname{Frob}_2\). There are no invariant directions rationally, because a fixed field unit is \(\pm1\); Dirichlet's unit theorem then gives characteristic polynomial \(T^2+T+1\) for \(\sigma\) on the rank-two unit lattice. Modulo seven its characters are 2 and 4, one dimension each. If \(p\) is inert and \(\operatorname{Frob}_p=\sigma^r\), the target order-seven factor has \(\sigma\)-character \(p^{r^{-1}}\bmod 7\), taking \(r^{-1}\) in \((\mathbf Z/3)^\times\). This is just residue Frobenius, not a choice of discrete logarithms.

In \(F_7\) the primes \(2,11,23\) have exponents \(r=1,2,1\) respectively, so the three target characters are all 2. In \(F_9\) the exponents are \(1,1,2\), so the target characters are \(2,4,4\). An equivariant map into each same-character block has rank at most one.

The following evaluations verify that no coordinate vanishes. Write \(\theta=\zeta_q+\zeta_q^{-1}\) for the indicated conductor \(q\), and \(u=\theta\) for \(q=7\), \(u=-\theta\) for \(q=9\). Reduce \(u^{(p^2+p+1)/7}\) in the polynomial ring modulo the defining monic cubic \(X^3+X^2-2X-1\) or \(X^3-3X+1\) and modulo \(p\). In the ordered basis \(1,\theta,\theta^2\), the result is:
$$
\begin{array}{c|ccc}
 &2&11&23\\\hline
 F_7&(0,1,0)&(5,5,8)&(21,2,8)\\
 F_9&(0,1,0)&(7,0,10)&(14,1,22)
\end{array}
$$
Both units have norm one, and all six results are nonidentity. So every local seven-primary map is individually onto. The actual joint ranks are one and two, giving the claimed cokernels. For instance, at conductor seven, using the projection of \(u\) as each coordinate's generator makes the simultaneous image the diagonal line, not three independent adjustments.

## The other factors at conductor seven

The inert norm-one orders at 11 and 23 are \(7\cdot19\) and \(7\cdot79\). The powers \(\theta^7\) have nonidentity coefficient triples \((9,3,8)\) mod 11 and \((9,14,9)\) mod 23. Thus the 19 and 79 factors fill independently; they have coprime orders and the original prime-to-seven factors already fill. Cubic norm splits off the rational residue units at 11 and 23 because 3 is invertible on their groups of orders 10 and 22. Norms of global field units are \(\pm1\), with the same sign at both added seams, leaving
$$
(C_{10}\times C_{22}) / \langle(-1,-1)\rangle \simeq C_{110}.
$$
The rational global signs on the original rational shores absorb the old sign factors independently. This proves the full Picard formula.

## Unbounded multiplicity in a fixed field

For \(F_7\), add any finite list of distinct primes \(p\equiv2\pmod{49}\), together with the original prime 2 and the same two cubic coordinates. Each is inert, its local relative seven-factor has order seven, and its target character is 2. The original prime 2 makes the rank-one upper bound attained, regardless of which new coordinates individually vanish. Thus with \(n\) new primes the seven-primary group is exactly \(C_7^n\). Dirichlet's theorem supplies arbitrarily long lists in this progression. No change of coefficient field is required.

These are Picard groups of the specified abstract orders. They do not construct line bundles on the geometric cycle image.
