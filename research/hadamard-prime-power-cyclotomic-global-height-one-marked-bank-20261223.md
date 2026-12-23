# All odd prime-power cyclotomic marks: global capacity p+1 with height-one simultaneous integral lifts

The [marked cyclotomic ten example](hadamard-integral-cyclotomic-ten-mark-six-sheet-capacity-20261223.md) has a uniform extension. The obstruction at the ramified prime and the local Frobenius order can be glued EXACTLY, with coefficient height one for the same marked lattice at every prime.

Let m=p^a be any odd prime power, z a primitive m-th root of unity, O=Z[z], n=phi(m)=(p−1)p^(a−1). Mark multiplication M by xi=−z on the power basis (1,z,...,z^(n−1)). The four standard sheets 0,I,M,infinity are unimodularly complementary: 1+z is a unit since Phi_m(−1)=1, and z is a unit. The integral commuting algebra is exactly O by the cyclic basis argument.

**Theorem.** Its global integral marked-compatible capacity is p+1. At every unramified prime ell≠p the corresponding finite-field capacity is ell^ord_m(ell)+1, and the capacity at the ramified prime (including the full reduction mod p) is p+1. A SINGLE global bank attaining p+1 is given by partial sums of the odd cycle, with every multiplication matrix and every pair-difference matrix of entry height at most one.

## Proof

The map z→1 gives O/(1−z)=F_p, since Phi_m(1)=p. Any unit-difference bank injects into this field, so there are at most p finite members (plus infinity).

Define x_j=sum_(i=0)^(j−1) z^(−i), for j=0,...,m−1. Then x_0=0, x_1=1 and x_(m−1)=−z=xi by summing all m roots. For j>i,
 x_j−x_i=z^(−i)(1−z^(−(j−i)))/(1−z^(−1)).
If j−i is coprime to p, the numerator's non-root-of-unity factor is a Galois conjugate of the denominator. The quotient belongs to O by the geometric sum identity and has norm 1 by norm cancellation; hence it is a unit. Select the EXACT index set {0,1,2,...,p−2,m−1}. There are p indices, distinct modulo p, and all pairs have unit difference. It contains all three marked finite members without changing basis. This achieves p+1.

**Height bound in that same marked basis.** Any x_j, any difference x_j−x_i for j>i, and any product of one of these by a basis vector z^b, is a consecutive cyclic sum of distinct m-th roots, with coefficients 0 or1 before reduction of degree. Write d=p^(a−1), so Phi_m(z)=1+z^d+...+z^((p−1)d)=0. Replacing a monomial z^((p−1)d+r), 0≤r<d, by −sum_(h=0)^(p−2) z^(hd+r) subtracts its indicator from each of the lower p−1 coefficients with that r. Each surviving coefficient is therefore a difference of two bits, in {−1,0,1}. Reversing a pair difference just reverses signs. Since these are the columns of the multiplication matrices, all of them have absolute entry height ≤1. No independent local relabeling, choice of scalar lift, or CRT height explosion is needed.

## Local comparison
For ell≠p, Phi_m splits modulo ell into distinct irreducibles each of degree f=ord_m(ell); this follows by Frobenius orbits on primitive m-th roots. The commuting algebra is the product of fields F_(ell^f), so a unit-difference bank of finite matrices has cardinality at most ell^f by projection into any field, and a bank of that size exists by matching independently all field elements, including the named 0,1,xi. At p, Phi_m mod p=(z−1)^n, hence every invertible difference is detected by its single F_p residue and the cap is p+1. As m divides ell^f−1, we have ell^f>=m+1>p. The smallest local capacity is therefore EXACTLY the ramified prime p; our global bank attains it simultaneously and has height one.

The same capacity persists over Z/ell^h: the marked operator remains cyclic (the power basis generates from 1), so the centralizer is (Z/ell^h)[z]/Phi_m, and a difference is invertible iff its mod-ell reduction is a unit. Any finite-field bank can be lifted with the exact original marks (arbitrary polynomial representatives for the other slots). Over Z_ell the same proof holds; no limit problem is introduced since the fixed polynomial lifts work at every depth. At p the explicit global bank already gives all required lifts.

## Two exact consequences

- For p=5,a=1, the canonical index bank is {0,1,1+z^-1,1+z^-1+z^-2,−z}; it is a different member of the twelve-bank global classification. At 2 the capacity is 17; the global cap is six.
- At binary prime the local capacity is always 2^ord_(p^a)(2)+1. If 2 is primitive mod p^a, this is 2^phi(p^a)+1. Yet global capacity depends only on p, NOT a: the full m-th odd cycle length, binary period, and matrix capacity distinguish every higher rung but the ramified residue bound remains exactly p+1. The geometric sum construction is the explicit reversible bridge. This is a precise Zsigmondy/odd-cycle arithmetic comparison rather than a purported proof of a Fermat-prime cutoff.

Links: [all-precision named Smith fork](https://github.com/eliottcassidy2000/math/commit/720a7a0ca90222e659698607f46fa96cf5570cb2), [delayed common-field fork](https://github.com/eliottcassidy2000/math/commit/477c94febfa907f4c51726af5f97c738e274ffba), [integral unimodular banks](https://github.com/eliottcassidy2000/math/commit/61cb389cff3f850aaad099525717de6dfcaa0ac4), [Catalan twin sandwich](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cross-ratio-twin-sandwich.md). Here the unit differences and height are controlled in the same integral frame at every prime, exactly the user's marked-lift objective in one nontrivial family. This arithmetic construction does not assert that a general collection of local Frobenius data admits such a global lift.
