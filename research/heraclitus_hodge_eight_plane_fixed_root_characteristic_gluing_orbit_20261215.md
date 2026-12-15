# The eight-plane anti-invariant root has a unique integral gluing model

The [single-node witness](https://github.com/eliottcassidy2000/math/blob/052d86fa1e5f37b4aeb38160728a0d654f2f19a3/research/hodge-eight-plane-fixed-node-nontrivial-dyadic-monodromy.md) gives an anti-invariant root a of square −2. In the [anti-invariant lattice computed by Weil](https://github.com/eliottcassidy2000/math/blob/c98315480734ca0f516499f7f22fb9fc2f21ac48/research/weil-hodge-residual-involution-integral-and-mod-two-fixed-defect.md), write
```
K = U ⊕ M(2),    M=U^19 ⊕ E₈(−1)^6 .
```
The isolated node's divisibility-one root belongs to a single orbit under the full integral isometry group of K. More precisely it can be sent to e−f in the unscaled hyperbolic plane U. The scaled orthogonal complement is exactly I_(20,67), and its index-two gluing to the root is along the **characteristic class** of that odd unimodular form. This is an integral lattice identification, not a statement that a chosen isometry is realized by a geometric loop.

## Computation valid for every root of this K

The same argument works for U⊕M(2) for any even unimodular M for which the divided complement is indefinite. Write a=(a₁,a₂,a_M). The equation a²=−2 reads a₁a₂+(a_M,a_M)_M=−1. Since M is even, a₁,a₂ are both odd. Pairings of a with the two U generators are then odd, and gcd of all pairings divides a²=−2, so its divisibility is one.

Let L=a^⊥∩K. For x∈L, x₁≡x₂ mod 2, because a has both U entries odd and the scaled part contributes an even pairing. Consequently every pairing on L is even. Choose g∈K with (g,a)=−1, and let b=2g−a∈L. Then K is obtained from Za⊕L by adjoining (a+b)/2: the map x↦(x,a) is onto and its even-pairing preimage is exactly Za⊕L. Thus the index is two. The determinant formula gives |disc L|=2|disc K|; since |disc K|=2^rk(M) and rk(L)=rk(M)+1, the divided form Q=L(1/2) is integral and unimodular with signature (20,67) in the eight-plane case.

The essential marked fact is that b mod 2L is the characteristic class of Q. Indeed for x∈L,
```
(b,x)_Q = (g,x)_K ≡ x₁ mod 2,
(x,x)_Q = x₁x₂+(x_M,x_M)_M ≡ x₁ mod 2.
```
In the first equality modulo 2 we use g₁+g₂ odd, coming from (g,a)=−1. This class is intrinsic: changing g changes b only by 2L, and unimodularity makes the characteristic class unique. The vector e+f model gives exactly the same characteristic gluing, since its complement is ⟨2⟩⊕M(2) with characteristic coordinate the divided ⟨1⟩.

## Exact orbit, and its limit

Q cannot be even unimodular because its signature difference 20−67=−47 is not divisible by eight. By the [classification of indefinite odd unimodular forms](https://www-fourier.univ-grenoble-alpes.fr/~peters/Books/QuadraticForms/QuadForms.pdf#page=69), Q≅I_(20,67); this is also the divided complement in the model e−f. Any isometry between the divided complements preserves their characteristic classes, so it carries the two gluing cosets into each other and extends to the full K upon sending a to e−f. No extra invariant survives in the abstract pair (K,a).

In this model the reflection exchanges e and f and fixes M(2), so its full integral conjugacy type on K is explicit. On the reduced binary plane it is the familiar shear in an isotropic basis (swapping its two isotropic lines). This explains why two independently pinned isolated-node loops have the same *abstract* integral action type; it does not identify their vanishing cycles after transport to one geometric basepoint, produce a conjugating geometric path, or prove anything about the restricted monodromy group or the outstanding residue certificate.
