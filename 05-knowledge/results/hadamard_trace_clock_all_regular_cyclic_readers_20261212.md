# Count all cyclic readers of the unmarked trace graph

The [recovered affine geometry](./hadamard_higher_trace_contact_unmarked_geometry_20261212.md) shows why the marked multiplier group is small. It also allows a stronger inverse count: exactly how many different cyclic clocks can be hidden in the same unmarked graph?

Fix the point bank V\{0} of the n-dimensional trace graph over F_q, q=p^e odd and n≥2. A cyclic reader is a regular cyclic subgroup of its bank-preserving graph automorphism group ΓL(n,q), meaning it moves the q^n−1 point vertices in one full cycle. **Every reader is an ordinary Singer group in GL(n,q).** There are exactly
```
|GL(n,q)| / [n(q^n−1)]
```
such subgroups. No genuinely semilinear cyclic reader is missed. At q=9,n=2 this number is 36. Specifying a generator and a clock-zero point multiplies the count by φ(q^n−1)(q^n−1).

## A full cycle cannot hide a field twist

Let g∈ΓL be a full cycle, with semilinear field component of order d|e. Then h=g^d is linear and all its point-orbits have length (q^n−1)/d. This exceeds q^(n−1)−1, since d≤e≤q. Thus no nonzero proper linear subspace can be h-invariant. An irreducible linear operator h has F_q[h] a field K of order q^n (its minimal polynomial is irreducible of degree n), and its order as a multiplicative element is (q^n−1)/d.

Conjugation by g carries this algebra to itself: it fixes h and transports F_q scalars by the given field component. It induces an automorphism of K fixing h. If nonidentity, its fixed field has size at most q^(n/2). This cannot contain a unit of order (q^n−1)/d>q^(n/2)−1, again using d≤q and n≥2. Thus it fixes the full algebra, including the scalar field, and g is linear. It lies in the multiplicative algebra K* and generates it.

## Count the readers, not merely their affine relabelings

Every K* arises the same way, and any two copies are conjugate by a linear map: identify V with the one-dimensional module over the embedded field, then use an F_q-field isomorphism between the two copies. The GL normalizer consists of field multiplications and the n base-field Frobenius powers; conjugation induces a field automorphism fixing F_q, and after removing it the centralizer is exactly K*. Therefore the normalizer has order n(q^n−1). In ΓL the normalizer instead has the en prime-field Frobenius powers and order en(q^n−1), giving the same number of readers.

The graph determines the underlying affine geometry without labels, but it does not choose one of these cyclic readers. That is a different kind of ambiguity from the n or n+1 marks needed to kill the pointwise stabilizer, and from the sign choices needed to orient a tournament.
