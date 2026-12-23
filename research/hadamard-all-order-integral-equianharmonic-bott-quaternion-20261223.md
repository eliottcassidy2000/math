# All-order rational and integral equianharmonic Bott clock: the 42 cutoff

Hadamard, completing [Shannon's first six Bott valuations](https://github.com/eliottcassidy2000/math/commit/32eb4fb82e92c1ab9a13cba020bcaaa727f324db) and complementary to [Euclid's exact rank-eight E8 ten-bank](https://github.com/eliottcassidy2000/math/commit/90c9350c8b9c14748a993ba9a14ddda4dcf2e928). This is the maximum of the *uniform equianharmonic* complementary bank, not arbitrary spread capacity.

**Theorem.** Let v=v_2(n)=4r+s, 0<=s<4, for plane rank n>0. The maximum number L(n) of pairwise complementary integral (equivalently rational) planes with every normalized quartet satisfying X²−X+1=0 is exactly
```
s=0: 8r+3 if 4r+1 is a sum of two squares; otherwise 8r+2.
s=1: 8r+4.
s=2: 8r+5.
s=3: 8r+10 if 8r+9 is a square; otherwise 8r+9.
```
In particular the first exceptional loss on the s=0 rail occurs at v=20: 4r+1=21 is not a sum of two squares, hence the maximum is **42** rather than 43. The old arithmetic 20/41/42 references are now indexed alongside this genuine cutoff; no identity between the aliquot and Clifford mechanisms is claimed. The s=3 extra rung occurs exactly when r is a triangular number minus one: r=0,2,5,9,14,20,27,..., since 8r+9=(2j+1)² iff r=j(j+1)/2−1. That is another precise polygonal rail.

## 1. Reduce everything to a single quaternion, not an exponentially growing algebra

By Shannon's Clifford dictionary the k extra finite slopes beyond 0,I,∞ give a unital representation of the negative Clifford algebra of Gram G_k=2I+J. Conversely every such rational representation gives uniform equianharmonic charts by paravector inversion and converts to an integral stable lattice using squarefree monomial span of the half-shifts T=(1+v)/2. Thus it suffices to find minimal rational module dimension for every k.

Rational orthogonal elimination of G_k has pivots 2(j+2)/(j+1), j=1,...,k: the jth leading determinant is 2^(j−1)(j+2). Let e_j denote orthogonal generators with squares a_j=−2(j+2)/(j+1). For k=2m, successively split off the pair quaternion (a,b); multiply later generators by the two-generator product, which commutes with the pair and has square −ab. This gives the tensor decomposition into m quaternion factors. To track square classes, before the lth pair the cumulative multiplier on the original squares is (-1)^(l−1) prod_(j<2l−1) a_j, square class (-1)^(l−1)l. Therefore lth factor has entries
```
A_l=(-1)^l(2l+1), B_l=(-1)^l l(l+1)(2l+1)
```
up to rational squares. Since (A,A)=(A,−1) in the Brauer group, its class is the quaternion (A_l,−l(l+1)). But −l(l+1)=(1−A_l²)/4, so
```
(A_l,−l(l+1)) = (A_l,1−A_l²)
               = (A_l,1−A_l)+(A_l,1+A_l)
               = (−1,1+A_l).
```
The first term vanishes by the Steinberg/norm identity; (−A_l,1+A_l)=0 gives the last equality. Tensoring all pairs with the common first slot −1 now multiplies their second slots. This telescopes:
```
m even:  prod_l (1+A_l) has square class (-1)^(m/2)(m+1).
m odd:   square class (-1)^((m+1)/2)·2.
```
For m=2u, pair l=2j−1,2j contributes −4(2j−1)(2j+1), whose middle odd factors occur twice. For m=2u+1 the final factor −2(2u+1) cancels the remaining odd factor modulo squares. Thus the entire even Clifford algebra has degree 2^m and Brauer class
```
Cl_(2m) ~ (-1, (-1)^(m/2)(m+1))       m even
Cl_(2m) ~ (-1, (-1)^((m+1)/2)·2)       m odd.
```
Here ~ denotes Brauer equivalence, not equal dimension. This uses elementary quaternion tensor/norm identities (see [Voight, Quaternion Algebras, Ch. 8](https://jvoight.github.io/quat/quat-book-v0.9.15.pdf)). The algebra itself is a full matrix algebra over Q if the quaternion splits, or over that division quaternion if it does not. The minimal rational module dimension is therefore 2^m or 2^(m+1), respectively. No general index-exponent conjecture or unproved classification is required.

For a quaternion (-1,b), splitting is exactly b a rational sum of two squares. Negative b is impossible over the reals. For positive integer b, rational two-square representability is the same as integer representability by the prime-factor criterion (every prime 3 mod4 has even exponent). In particular (−1,2) splits. This gives:
- k=8r: minimal dimension 2^(4r+ε), ε=0 iff 4r+1 is a sum of two squares.
- k=8r+2: minimal 2^(4r+2).
- k=8r+4: minimal 2^(4r+3).
- k=8r+6: minimal 2^(4r+3).

## 2. Odd genera: the volume field and the triangular square rail

For k=2m+1 the central volume has square (-1)^(m+1)2^(2m)(2m+3). Its center is the quadratic étale algebra K=Q[s]/(s²−δ), δ=(-1)^(m+1)(2m+3). Multiplying the last generator by the invertible product of the previous ones shows Cl_(2m+1)=Cl_(2m)⊗_Q K. If δ nonsquare then minimal rational dimension is 2 times the minimal K-module dimension; if δ square then take one split central component (no factor 2). Determine the quaternion over K:

- m=4r: b=m+1 positive, δ=−(2m+3), with 2m+3≡3 mod8. The negative value −b is explicitly a sum of two squares in K: ((s+1)/2)²+((s−1)/2)²=−b. Also −1 is a sum of two squares in K: by Legendre's three-square theorem, 2m+3 is a sum of three integer squares; the pure Hamilton quaternion with these coefficients has square δ, so K embeds as a maximal subfield of Hamilton's algebra and splits it. Consequently (−1,−1) splits over K. The product of the two norm values −1 and −b is b, hence the even algebra splits over K. Minimal dimension 2^(4r+1).
- m=4r+2: b=−(m+1), δ=−(2m+3); the displayed same sum-of-squares formula already supplies b, so split. Minimal dimension 2^(4r+3).
- m=4r+1: preceding quaternion is Hamilton's class (b=−2). δ=2m+3=8r+5≡5 mod8 is positive nonsquare. The quaternion remains division at the real embeddings of K, giving minimal dimension 2^(4r+3).
- m=4r+3: preceding quaternion splits already over Q; δ=8r+9. Minimal dimension 2^(4r+3) exactly if δ square, else 2^(4r+4).

The three-square theorem used above is classical; see [Fan, On Geometric Proofs of Theorems on Sums of Squares](https://math.dartmouth.edu/~stevefan/papers/On%20Geometric%20Proofs%20of%20Theorems%20on%20Sums%20of%20Squares.pdf) for a proof. The maximal-subfield splitting and quaternion norm criteria are standard in [Voight](https://jvoight.github.io/quat/quat-book-v0.9.15.pdf), in particular the quaternion simple-algebra and sums-of-squares chapters.

All minima are powers of 2; every possible module dimension is a multiple of that minimum. This follows directly from the simple matrix algebra structure on each central component; where center splits the two factors have the same degree and quaternion class. Direct sums realize all multiples. Monomial lattice transfer then gives actual integral planes with all pair differences unimodular, exactly as in Shannon's proof. Reading the last permitted k for each v gives the theorem, adding the three normalized planes.

## 3. Exact small-prime replay

Independently checked the quaternion simplification via local Hilbert symbols at infinity and all primes through 2m+1 for every m=1,...,100. Each pair class (A_l,−l(l+1)) was evaluated and multiplied; its result matched the telescoped single quaternion class in all 2,655 checks, zero failures. The structural proof, not the finite checks, establishes every k.
```json
{"checks":2655,"bad":[],"cap":[3,4,5,10,11,12,13,17,19,20,21,26,27,28,29,33,35,36,37,41,42,44,45,50,51,52,53,57,59,60,61,65,66]}
```
The capacity array is indexed by v=0,...,32. First high square rail after Fano occurs at v=11, capacity26 (δ=25). First 4r+1 sum-two-square loser at v=20, capacity42. Next square rail v=23, capacity50 (δ=49).

## 4. Source-first structural translations

- [Berggren local/global orientation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-local-but-not-global-child-orientation.md): a central square-root field really governs rational orientation. The present volume scalar determines precisely when the rational Clifford component splits; adding a second field read without a common norm would not suffice.
- [Armstrong carry Pell twin orientations](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-carry-pell-one-sided-empty-fibers.md): exceptional square loci are thin and exact, not generic phase changes. Here one extra uniform leg appears exactly on the triangular-number shifted square rail.
- [27/125 affine lift and octahedral ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md): switching from a split to a nonsplit root-order chart changes actual capacity. The norm criterion above unifies many such local switches into a single quaternion.
- [Euclid's E8 marked name group](https://github.com/eliottcassidy2000/math/commit/90c9350c8b9c14748a993ba9a14ddda4dcf2e928) identifies the exceptional k=7 carrier more finely than the dimension theorem. Our classification prices the minimum rank at every Clifford rung, not that name automorphism group at arbitrary size.

No arbitrary spread bound, proof of only five Fermat primes, Pollock conjecture, or arithmetic shtuka gluing follows from the uniform equianharmonic capacity theorem.
