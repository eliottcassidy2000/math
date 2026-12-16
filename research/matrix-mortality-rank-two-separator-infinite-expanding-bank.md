# A decidable infinite expanding-return subclass of two-generator 3D mortality

Combine the [rank-two separator and exterior-square reduction](https://github.com/eliottcassidy2000/math/blob/5e537649e84d9e72d9a0080d87436ae7b5d7283f/research/matrix-mortality-low-cell-marked-return-and-integral-lattice.md) with the [finite inverse interval for expanding affine seams](https://github.com/eliottcassidy2000/math/blob/fc7c40033ee2d5fa486cf254e9c29b526590b227/research/matrix-mortality-expanding-affine-exact-reverse-graph.md). The nontrivial issue is that a rank-two separator produces *infinitely many* return generators. One can still build the exact finite reverse graph without enumerating that bank.

Let A be nonsingular over Q in dimension three and B=UV have rank two, with U injective and V surjective. Let C_n=VA^nU for n≥0. Assume the set F of singular C_n is finite. Assume also there is a given rational projective chart and a common rational affine lattice so that the nonsingular C_n, in normalized coordinates, have the form x↦a_n x+b_n with integer a_n,b_n, |a_n|≥2, and known K≥0 satisfying |b_n|≤K(|a_n|−1) uniformly. Assume the finite rank-one image and kernel addresses in this chart lie on the same affine lattice (the infinity address can be included separately). These are promises about the induced bank; no general method for proving the promises is asserted.

**Theorem.** Under these promises, mortality of A,B is decidable.

First obtain the finite set F, without an a priori largest n. Its definition is the zero set of the order-at-most-three sequence (∧²V)(∧²A)^n(∧²U). Query small-order Skolem on a shifted tail to decide whether any root remains, find the next one by enumeration when it does, and stop after the first empty tail. If some C_n is zero, the answer is yes. Otherwise take the finite rank-one C_n as the separators of the induced bank. A product in that bank can be zero only when a word of nonsingular C_n takes the image address of one separator to the kernel address of the next: compositions across any intervening rank-one factor multiply the resulting scalar. Conversely any such return gives a zero product, and the outer U,V then give a mortal word in A,B.

For a finite target y, choose an integer R≥max(K,|y|) in the normalized chart. A predecessor under any of the nonsingular maps satisfies
```
|x| = |y−b_n|/|a_n| ≤ (R+K(|a_n|−1))/|a_n| ≤ R.
```
Thus reverse reachability from y stays in the finite integer interval [−R,R]. Infinity is separately fixed by every nonsingular map, so a finite/infinite mixed return is impossible and an infinity-to-infinity return is immediate.

For any ordered candidate edge (x,y) in this interval, its existence is the statement that
```
(- or + sign immaterial)   det(C_n (x,1), (y,1)) = 0
```
for at least one n outside F, using homogeneous vectors in the fixed rational chart. This scalar is order at most three by Cayley–Hamilton for A (fixed rational chart changes only the input and output vectors). Check all n up to max F by exact multiplication, excluding F, and apply the small-order Skolem decision once to the remaining tail. If F is empty, no separator exists and all C_n are invertible, so the original bank is immortal. An ordinary finite graph search now decides each marked separator return. This step is not a requirement to find one n that works on multiple edges; each edge is independently realizable by one allowed generator, and the projective vertex is the common state between successive edges.

Thus an infinite induced generator bank is compatible with decidability when its inverse dynamics has a uniform height bound and each exact edge is a low-order scalar zero problem. Removing the finite-singularity promise or the rational expanding chart is not justified by this argument.
