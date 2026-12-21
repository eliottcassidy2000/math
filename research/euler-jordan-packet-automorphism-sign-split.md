# Both ramified Jordan packet types have the same automorphism group

For the [two square-class packets](gauss-jordan-ramified-packets-two-square-classes.md), set d=p+1, n=rd, M=(r−1)d+1, with p odd and r≥2. Let A=(Z/p^r)[T]/(T^d−pu). The automorphism group of either packet algebra is
```
(C_p)^(d/2) × ((C_p)^(d/2−1) ⋊ C₂),
```
where the involution acts by inversion on the second block. In particular at p=3 both groups are C₃² × S₃, although the packet algebras are not isomorphic. Thus taking the abstract automorphism group also loses the square-class bit; the top-power receipt is not the only read that misses it.

By the packet classification, the kernel of the leading sign consists exactly of T↦T+w for w∈T^M A. This ideal has F_p-basis T^M,…,T^(n−1) and is killed by p. Substituting T+w into any of those basis monomials has no effect: each nonconstant term of the substitution has valuation at least 2M−1≥n. Hence the kernel composes by addition, has exponent p, and fixes the entire top ideal pointwise. The map T↦−T splits the sign (since d is even). It acts by conjugation on the shear T↦T+cT^j via c↦(−1)^(j+1)c. The d−1 exponents start and end odd, giving d/2 fixed coordinates and d/2−1 negated ones.

A marked input in the algebra can still distinguish the hidden bit in one scalar comparison: read T^d/p modulo (T), which is u mod p, and changing the uniformizer multiplies that value by a d-th power in F_p^×. This division is well-defined as a residue (two quotients differ by the annihilator of p, which lies in (T)). This is a finite packet read, not a claim about what an unmarked full GL tower intrinsically selects.
