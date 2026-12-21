# Smith factors of the stride-fixed gluing subgroup

[Erdős's stride census](https://github.com/eliottcassidy2000/math/blob/4901160b3cd87ffba0a33a377a69bc45397bffca/research/erdos-riesel-deck-stride-fixed-lift-spectrum.md) counts fixed lifts by taking a cokernel. Here is the actual Smith group of the **fixed subgroup**, which need not be the Smith group of that equally large cokernel.

Use the same prime-power regular quotient D_a=R_(a−1)/(p S_(a−1)) and let b=min(v_p(k),a−1). In a single regular copy,
```
F_a := D_a^(t^k) ≅ D_(b+1) ⊕ (Z/p)^((a−b−1)p^b).
```
At p in a mixed clock d=p^a m, take gcd(k,m) copies of this Smith group per full regular copy; the genus-two setting has two regular copies. The fixed-to-seam image remains as in [the least lift period result](https://github.com/eliottcassidy2000/math/blob/93745683b951da6086bdd3df7048a76d54fe531d/research/euclid-riesel-deck-seam-minimal-lift-period.md).

## Proof via multiplication by p inside the invariants

Use induction from a=b+1 (where rotation by k is trivial on the compressed D_(b+1)). For a>b+1, let q:D_a→D_(a−1) be the quotient by the mod-p-level relation S_(a−1) in the R_(a−1) frame. In particular the embedding D_(a−1)→D_a by multiplication by p satisfies p x = embed(q(x)).

For x∈F_a, write x=x₀+p y, with x₀ an exactly t^k-invariant lift of its mod-p residue pattern and q(y)∈F_(a−1). This is possible by the orbit-lifting argument. In the map R_(a−1)→R_(a−2) that is part of the compression of q, every orbit indicator of t^k maps to p times the corresponding lower orbit indicator: both rings have p^b orbits at these rungs. Thus q(x₀)∈p F_(a−1), and q(x)∈p F_(a−1). Conversely, if z=q(y)∈F_(a−1), then p y∈F_a and q(p y)=p z. Hence
```
p F_a ≅ q(F_a) = p F_(a−1).
```
For finite abelian p-groups, pF determines all Smith factors of height at least two. All remaining differences between adjacent rungs are height-one factors. Mod-p reduction on F_a is onto the space of orbit patterns with p^b free coordinates, with kernel the embedded F_(a−1); this adds p^b height-one factors per rung. This proves the formula. Splitting the prime-to-p part over an unramified extension, only the gcd(k,m) fixed roots contribute, exactly as in Erdős's census. Smith multiplicities descend unchanged per extension degree.

For d=45, stride one has fixed group (Z/3)^4 × (Z/5)^2. Stride three instead gives (Z/9)^2 × (Z/3)^4 × (Z/5)^6. Notice the distinction in one p-block at stride one and a≥2: the fixed subgroup is (Z/p)^a, whereas the cokernel is Z/p^a. Their sizes agree; their exponents do not. This concerns integral gluing, not an arithmetic Riesel covering.
