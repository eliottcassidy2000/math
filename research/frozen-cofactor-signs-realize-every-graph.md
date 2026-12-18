# Every signed graph is an exact p-adic unit gluing test

**Proved in the frozen-lattice model.** [The two-anchor sign obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e69cc8f6e359a9cd96a8e083b5070bc7624535f0/sources/frozen-anchor-exact-padic-sign-gluing.md) extends to arbitrary signed graphs. In particular no bounded number of simultaneous prime comparisons can certify the existence of one common sign vector in unbounded rank, even when each retained frozen span is saturated and every local determinant has absolute unit value exactly.

Let G be a finite loopless signed graph on k vertices, with sign s_e=±1 and one distinct odd prime p_e for each edge e=ij. Let N be the product of these primes, and write
```
L = {y in Z^k : y_i − s_e y_j ≡ 0 (mod p_e) for every e=ij}.
```
The edge-functional map onto the product of the F_(p_e) is surjective by CRT: each local row is individually surjective. Thus L has index N. Choose an integer column basis B of L. Each row of B is primitive: to make the i-th coordinate of some y in L exactly 1, assign y_i=1, complete the edge equation at each prime (if i is on the edge, assign its other endpoint s_e), and apply CRT to the other coordinates. So the i-th coordinate projection L→Z is surjective.

For each row ℓ_i of B freeze a lattice basis of ker ℓ_i. It is a saturated rank-(k−1) lattice, and the determinant with a final column x is ℓ_i(x), choosing the orientation of its frozen basis appropriately (in rank 1 the sign is immaterial). Indeed, a lift with ℓ_i=1 completes that basis to a unimodular frame. Demand that one x make all k determinants literally ±1; set y=Bx to read their named signs. At p_e, an exact sign vector is feasible iff y_i=s_e y_j, since L⊗Z_(p_e) has just the single edge condition and p_e is odd. At any other prime all sign vectors are feasible. Over Z a sign vector is feasible precisely when all edge equations hold at once. Each feasible vector corresponds to exactly one x, since B is nonsingular.

Hence integral solutions exist iff every cycle has positive sign product. In the balanced case, each connected component has one independently chosen starting sign, so there are exactly 2^(number of components) integral solutions. In the unbalanced case, the smallest set of suspect prime tests with no **common** sign is exactly the length of a shortest negative cycle. This follows by propagating signs down spanning trees of the retained graph. It is different from asking whether each test has an independent local sign: that test always passes. For the construction the index N is minimal, because realizing each assigned mod-p linear restriction individually already forces p|det B.

## Examples and marks

Take y1=y2 mod3, y2=y3 mod5, and y3=−y1 mod7. One basis matrix is
```
B = [21 14 13; 0 5 1; 0 0 1].
```
Its determinant is 105; the rows are primitive. Both signs exist separately at each prime, and every pair of primes admits a common sign; all three together do not. A negative cycle of any length has the same property with “every proper subset.” Dense complete graphs behave differently: choose a root, and the triangles through it force all pair signs. On K4 this is three XOR checks on the six comparisons. The pentagon analogue retains a first obstruction of length five if the diagonals are not present.

One may also impose a shared chart x≡a mod M with gcd(M,N)=1 while preserving the *existence of independent exact local lifts* in the unbalanced examples: choose a fixed sign vector y0 and take a=B⁻¹y0 modulo M. At primes dividing M the same y0 lifts exactly since B is invertible there; at the edge primes choose their local signs independently. There is still no integral unit lift even without the mark. The shortest-cycle statement concerns the unmarked prime bank: if the mark fixes a sign vector, it is itself an extra comparison and can shorten the witness.

## Scope and prior links

This builds on [the exact finite signed-cofactor test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f8853aa911605404f863bd6b9d06ad4bf679a8f8/sources/frozen-unit-anchors-exact-finite-modulus-test.md). The new point is an inverse realization: every graph relation, with arbitrarily long minimum prime certificate, occurs with primitive cofactor rows rather than being merely a formal system. Compare [the graph-cut-space classification of affine sign charts](https://github.com/eliottcassidy2000/math/commit/c83f88572fe2ec36800c79e02a4ebfbde8481afb), [the four-vertex metagraph’s literal pentagon holonomy](https://github.com/eliottcassidy2000/math/commit/9496f69eb9dc8577d570358eda2665d28e5ff4aa), and [the Lonely Runner p=31 signed endpoint graph](https://github.com/eliottcassidy2000/math/commit/d9eee02799ec60c08b9f04cc7feada75dc22d3d0). A transported sign, a slot permutation, and a threshold-crossing endpoint are different carriers. Only the first is being realized here. In a genuine marked comparison the next test would be whether its sign vectors reduce to one cut-space coset or need higher arity residue equations; no conclusion about the existence of an absolute shtuka follows.
