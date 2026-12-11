# The missing eigenline phase has an exact first-height distribution

[Hadamard's polarized local gluing example](hadamard_absolute_shtuka_polarized_local_gluing_height_gap_20261211.md) gives two integral lifts with the same local comparison but very different real height. The phenomenon is not confined to a special modulus s⁴+1. For every sufficiently large prime p≡3 mod 4, **one and the same local polarized class contains a positive fraction of global lattices whose shortest squared height exceeds p**, along with a lattice of shortest squared height 2. Below p there is an exact distribution law in the fixed marked eigenline frame.

Use L_u={(x,y)∈Z²:x≡uy mod p} for u∈F_p^×, with the same split F,V and alternating form as in Hadamard's example, taking the prime power q≡1 mod p. Each square class of u gives a single marked-line-preserving local polarized class: use diag(s,s^(-1)) at p when u'/u=s², and the identity elsewhere. This also transports endomorphism multiplication and the trace pairing as before. Let H(u)=min_(0≠v∈L_u)||v||₂² in the one fixed Euclidean frame, not in varying local frames.

## Exact count below the area threshold

For real X<p, consider primitive integer vectors (x,y), xy≠0, x²+y²≤X, modulo simultaneous negation. A vector on this list determines exactly one unit phase u=x/y mod p. Two listed vectors with the same phase have determinant divisible by p, but Hadamard's determinant bound gives absolute determinant at most X<p. Hence their determinant is zero and primitivity makes them the same up to sign. Conversely, a shortest vector of squared length ≤X in L_u must have nonzero coordinates and be primitive: a zero coordinate forces the other to be a multiple of p, and a nontrivial common divisor is coprime to p so can be divided out while staying in the lattice. We have a bijection from the primitive disk vectors modulo sign to phases with H(u)≤X.

For p≡3 mod 4 the reflection (x,y)↦(−x,y) preserves the disk and exchanges the two quadratic classes of the phase, since −1 is nonsquare. Thus, in **each** local class, the exact count is a quarter of the number of ordered primitive nonzero-coordinate integer vectors in that disk. In particular, for each fixed 0<α<1,

    #{u in one class : H(u)≤αp} / ((p−1)/2)
       = 3α/π + O(log(p)/√p).

For the count, use Möbius inversion and the elementary disk count πR²+O(R+1) for radius R=√X: the ordered primitive count is 6X/π+O(√X log(2X)). At X=p the same determinant argument still works for p≡3 mod 4: determinant ±p would require equality in the two length bounds and hence a squared length x²+y²=p, impossible for these primes. Therefore the limiting fraction in each class with H(u)>p is 1−3/π>0. The square phase u=1 has H=2, giving the unbounded ratio within a fixed local class at every sufficiently large such prime, rather than a specially chosen composite modulus.

No full distribution above the area threshold is claimed: at larger heights distinct primitive slopes can share one residue, and the exact determinant-p pair counts become necessary. For the absolute comparison program the usable lesson is that the omitted phase has an observable real distribution even after polarization, local multiplication, and the two labeled lines are held fixed. A signed inverse or reciprocal symmetry alone does not control the marked height. This is a concrete split-lattice model, not a construction of an absolute shtuka.
