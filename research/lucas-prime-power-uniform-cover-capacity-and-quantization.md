# Prime-power Lucas windows have a quantized uniform cover

The [complete binary cyclic-bank rule](https://github.com/eliottcassidy2000/math/blob/bb2b19e873d9e84fd01b8f9569b67e737e3d20cd/research/gilbreath-lucas-all-optimal-cyclic-banks-and-forbidden-starts.md) has an exact p-ary version. This is a Lucas-support theorem over a prime-power cyclic carrier. It does not assert that the signed absolute-difference apex transports mod p for odd p; that parity-specific reason for the observer belongs only to p=2.

Let N=p^m, d=Σ d_i p^i<N, and S={Σ s_i p^i:0≤s_i≤d_i}. Let F be the set of full digits d_i=p−1 and let u=∏_(i∉F)(d_i+1). Use distinct window starts and integer (not mod-p) coverage.

**Uniform positive coverage is possible exactly at r=u,2u,…,p^|F|u.** With forbidden starts, root capacity computed by a p-ary trie truncates this list. In particular an incomplete nonzero digit creates a genuine obstruction to a onefold uniform cover. Example: p=3, N=9, d=5 has base-3 digits 12 and |S|=6. There is no uniform single cover; the first uniform cover is twofold with three starts, e.g. {0,3,6}.

## Proof

At a nontrivial root of unity of order p^(j+1), the support polynomial
```
   S(z)=∏_i (1+z^(p^i)+⋯+z^(d_i p^i))
```
vanishes exactly when j is full. For i<j, the order of z^(p^i) is at least p², greater than d_i+1. At i>j the factor has positive constant value d_i+1. For i=j its value is zero iff its length is p. Therefore a start bank A gives uniform coverage iff its start polynomial vanishes at the primitive roots of orders p^(j+1) for all j not full. Equivalently, every low-bit-prefix trie node at a nonfull level has the same occupied-leaf count in all p child classes. Indeed the coefficients of the remainder modulo z^(p^(j+1))−1 in each family a,a+p^j,…,a+(p−1)p^j must agree by divisibility by the cyclotomic polynomial Φ_(p^(j+1)).

An admissible subtree beginning at depth j has size q times p to the number of nonfull digits at or above j. At a nonfull level, copy the same q colors into all children; at a full level, partition them among children. The root quota q gives |A|=q p^(m−|F|) and coverage |A||S|/N=q u. The argument decomposes every such bank into q disjoint minimum positive uniform banks. Their possible quotas with an arbitrary available-start mask come from a leaf capacity 0 or 1, p-way minimum at nonfull digits, and p-way sum at full digits. All integer quotas up to capacity can be constructed by the same color descent.

For counts, use the leaf polynomial 1+z. At a full level take the p-th ordinary power of the child polynomial. At a nonfull level replace Σ a_t z^t by Σ a_t^p z^(pt). The recursion depends on which digits are full, whereas the coverage multiplier remembers the magnitudes of all incomplete digits. This separates the trie geometry from the coverage normalization.

This is exact for uniform banks; an uneven bank may cover every site at least r times without r being a possible uniform value. The additive cyclic board uses genuine carries; the Fourier argument is what makes the low-digit tree description exact.
