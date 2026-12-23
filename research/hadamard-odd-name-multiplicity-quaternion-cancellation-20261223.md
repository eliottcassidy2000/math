# Odd-name determinant price on arbitrary Clifford multiplicity and nonsplit even carriers

Hadamard, extending [Shannon's odd-name minimal split determinant gate](https://github.com/eliottcassidy2000/math/commit/43df58a6dfa3407108cdf340dcbbf599beb30464) using the [all-order rational Clifford classification](https://github.com/eliottcassidy2000/math/commit/405e6be72db3863ffd714f7b018da0bda62c9004). Scope: uniform equianharmonic banks and adapted integral lattices, not arbitrary tournament automorphism towers.

## Split even algebra: parity of multiplicity, not just rank

Let k=2v>=4, Clifford algebra Mat_d(Q), d=2^v. Take plane representation of dimension n=db, the direct sum of b copies of its simple module. Let s=sf(v+1). As Shannon proves, the reflection of two extra slope names has an ambient representative Λ on one copy, normalized rationally to Λ²=(-1)^v s I. On the b-copy representation every rational lift of that reflection is Λ⊗P with P in GL_b(Q): after composing one lift's inverse, the named centralizer is the common plane frame commuting with every slope, hence Mat_b(Q). Every odd permutation is this one times an even integral lift.

The determinant index of an integral odd-name morphism is
```
|det(Λ⊗P)| = (s^b |det P|²)^d.
```
The base rational number must itself be a positive integer if the displayed dth power is an integer. Its valuation parity is b times that of s. Thus the exact universal minimum possible index on adapted lattices is
```
s^d if b odd;
1 if b even.
```
Proof of sharpness: on each pair of multiplicity slots use P=[[0,1/s],[1,0]], so P²=I/s, det P=−1/s and (Λ⊗P)²=(-1)^v I. It commutes with the common even name action and normalizes the finite even-lift group exactly as Λ does. The sum of its finite orbit of an integral bank lattice is an integral bank lattice: each image still splits as sum along any two named planes, and the sum of such lattices retains every decomposition. If b odd, take direct sum of these paired constructions and the original one-copy lattice enlarged by Λ as in Shannon; the latter has index s^d. If s=1, the one-copy odd lift is already finite-order. This proves both the lower bound on every lattice and attainability on a suitable common lattice. In particular the non-square obstruction is a genuinely *unpaired* multiplicity obstruction: b=2 always repairs it.

## Nonsplit even algebra: the quaternionic commutant cancels the price

Suppose Cl_(2v) is nonsplit, hence a matrix algebra over a rational division quaternion D. Its simple module has rational plane dimension d=2^(v+1), and the commutant is D^op. The same explicit rational Λ from the even volume and difference generator is a lift, with Λ²=(-1)^v sI. It acts by Clifford multiplication, so commutes with every element of this quaternionic commutant. We show there is P in D^op with P²=±1/s, thus the odd lift ΛP has square ±I and can have unit index even on one copy.

The telescoped classification makes this elementary:
- v≡0 mod4 and nonsplit: D~(-1,v+1), so a quaternion generator has square v+1=s t². Divide by st to obtain P²=1/s.
- v≡2 mod4: D~(-1,−(v+1)), giving P²=−1/s the same way.
- v≡1 mod4: D is Hamilton's class (-1,-1); v+1≡2 mod4, hence its squarefree part s is even and not of the excluded three-square shape. Legendre gives s as sum of three squares, hence Hamilton's has a pure quaternion of square −s. Divide by s to obtain P²=−1/s.
- v≡3 mod4: Cl_(2v) is split, so no remaining case.

Therefore every nonsplit even rank admits an adapted integral lattice carrying an odd-name automorphism, and so all name permutations. The sign of its square from this construction is + for v≡0,1, and − for v≡2 (mod4); no claim these signs classify all possible odd lifts. Arbitrary multiplicities follow by direct sums.

Why the finite orbit enlargement still works despite larger commutant: choose the canonical even lifts by the chart formulas, whose matrices belong to Mat_2(Cl) acting via the representation. Their named kernel INSIDE that algebra is its center Q, because a map fixing 0,I,infinity is diagonal and must commute with every generator in Cl. Hence the integral even-lift group has scalar kernel ±1 and is finite (each name has at most two such lifts). Conjugation by Λ normalizes it: same even name, determinant ±1, and relative lift inside Mat_2(Cl), so only sign difference. P commutes with that whole algebra. A finite-order odd ΛP together with the finite even group therefore generates a finite group, and the same finite-sum lattice argument applies. This does not identify the full nameless kernel on arbitrary lattices (which can be larger than the canonical spin subgroup).

## Odd split center: balance the chirality instead

At odd k with split volume center Q⊕Q, let a,b be the multiplicities of the two simple real/rational chiral components of equal dimension. An odd-name reflection negates the volume, so exchanges the components. A full-rank rational odd-name map exists iff a=b. Necessity follows from the dimensions of its two exchanged eigenspaces. For sufficiency identify the opposite generators with minus the first representation's generators. With difference generator w=(v_i−v_j)/2 on the first, w²=−I, the operator
```
G=[[0,w],[w,0]]
```
exchanges chirality and conjugates the generators by the actual reflection (conjugation by w alone is negative reflection). It fixes 0,I,infinity as a diagonal ambient frame and induces the odd transposition. G²=−I. Canonical even lifts on each simple component have finite image (kernel signs), hence finite on their direct sum; odd G normalizes this finite lift group because it is a lift of a name transposition and conjugates the canonical formulas (equivalently it normalizes the equations in both full matrix components, where any two same-name lifts differ by scalar on each block, fixed to signs by restriction determinants). Construct each component's integral lattice and take common finite orbit sum. This gives integral odd lift on an adapted balanced-chirality lattice. Without balance no rational full-rank odd lift exists, let alone an integral one.

There is no assertion here about the other odd-k nonsplit-center cases.

## Archive bridges

- [Catalan odd/even cycle-port kernels](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-odd-even-cycle-port-kernels.md): paired even components route without residual cost while a singleton odd component has a compulsory price. Here parity of the multiplicity is exactly the residual squarefree determinant obstruction.
- [Collatz silent-swap separated reservoirs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-silent-swap-coprime-gluing-by-separated-reservoirs.md): use matched independent lanes to realize a compatibility condition jointly instead of separate local repairs. Here two multiplicity slots cancel the single scalar square class explicitly.
- [Adversarial prefix deletion witness budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adversarial-prefix-deletion-saturates-extra-read-budgets.md): increasing resources need not remove a residual obstruction until the right structural pairing occurs. The unpaired multiplicity has exact unavoidable index s^d no matter how many paired slots are present.
- [E8 metric chirality cone](https://github.com/eliottcassidy2000/math/commit/f22a64d2449984ab280c28bb205b7c4cf088012e): the same a,b multiplicities govern the ab anti-intertwiner metric parameters. Balance restores odd names; metric freedom exists whenever both chirality types occur, a distinct condition.

No general ordinary automorphism tower period, absolute shtuka, or Collatz termination claim follows.
