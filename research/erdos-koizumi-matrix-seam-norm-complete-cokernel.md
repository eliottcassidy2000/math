# A matrix seam turns the domino-strip defect into a norm cokernel

This combines the [positive scalar Smith law](https://github.com/eliottcassidy2000/math/blob/3ac6b7fecbece3a15f4487583b3afa1f645980a5/research/koizumi-positive-cycle-complete-smith-form.md) and the [negative scalar all-height law](https://github.com/eliottcassidy2000/math/blob/31f14928f197b0ad31cb40971a77494c7aefd470/research/riemann-koizumi-negative-cycle-all-height-smith-law.md) in one marked integral presentation. The new ingredient is an arbitrary invertible integral matrix on the seam. General matrix twists are strip operators, not ordinary signed domino tilings.

## The law

Put a copy of a free abelian group L on each vertex of an even cyclic base of length 2m. Write z for the one-site shift with z^(2m)=T, where T is an automorphism of L (the reverse shift uses T^(-1)). Use horizontal operator A=z+z^(-1) and identity vertical edges on the n−1 physical layers. The checkerboard separates into two off-diagonal blocks. For each block, put d=gcd(m,n), N=n/d and K=I+T+⋯+T^(N−1). Its cokernel is
```
(coker(T^N−I))^(d−1) ⊕ coker(K).
```

Eliminate all but the first layer by the Dirichlet recurrence, as in the scalar proof. At the far boundary the first layer satisfies the relation
```
u_n(z+z^(-1)) = z^(-(n−1)) (1+z^2+⋯+z^(2n−2)).
```
The prefactor is invertible. The elimination respects the alternating layer coloring: each pixel of the first layer generates a class in its own shore, and the final relations use only even shifts after removing the prefactor. Thus each shore has the same presentation on the variable y=z², with y^m=T and 1+y+⋯+y^(n−1)=0. For n=1 the cokernel is zero directly.

The norm relation implies y^n=1 by multiplication by y−1. Imposing y^m=T and y^n=1 gives, by Bézout,
```
T^N=I,      y^d=T^v,      uN+v(m/d)=1.
```
Conversely those last two relations give y^m=T and y^n=1, so this first reduction is exact over the integers. Before enforcing the full norm, the resulting module is d copies of W=L/(T^N−I)L, using y^i for 0≤i<d. Now
```
1+y+⋯+y^(n−1) = (1+y+⋯+y^(d−1)) ∑_(j=0)^(N−1) T^(vj)
               = (1+y+⋯+y^(d−1)) K
```
on W. The second equality holds since v permutes the residues mod N and T^N=I on W. The image is precisely the diagonal copy of K W: multiplying by y fixes that image since TK=K on W, and the original generators include all of L. Subtract the first coordinate from the other d−1 coordinates to split off the diagonal quotient. Finally W/KW=L/KL since T^N−I=(T−I)K. This proves the formula without dividing by N, including at bad primes.

## Scalar, Jordan and parity controls

* T=+1: the formula is ℤ^(d−1)⊕ℤ/N at every height. T=−1: it is (ℤ/2)^(d−1) for odd N, and ℤ^d for even N. For odd n, gcd(m,n)=gcd(2m,n), recovering the two original scalar results.
* For T=[[1,1],[0,1]], K has diagonal N and upper-right entry N(N−1)/2. Its two Smith slots are N,N at odd N, but N/2,2N at even N. The step from scalar signs to a matrix seam really changes the prime-power slots.
* **Same full binary strip, different integral cokernel.** Use m=2,n=4 and compare T=I₂ with T=[[1,2],[0,1]]. Both T and T^(-1) agree mod 2, so every binary recurrence and boundary read on the strip agrees. Each shore nevertheless has cokernel ℤ²⊕(ℤ/2)² for the identity seam, versus ℤ⊕(ℤ/2)²⊕ℤ/4 for the shear seam. These are synthetic controls, not examples of different prime-gap heights with a common prime history.

Exact finite replay: take m=2,…,6 and n=1,…,14, and each of I₂, −I₂, the two upper-unitriangular shears with upper entries 1 and 2, the quarter turn [[0,−1],[1,0]], the swap [[0,1],[1,0]], and [[2,1],[1,1]]. Build the 2m×2m integer matrix on the 2-coordinate y-lattice of length m: its block in row i and column j for y^k is T^((j+k−i)/m) iff i≡j+k mod m, else zero. Sum for 0≤k<n. Integer Smith reduction agreed in all 490 cases with the direct-sum matrix (d−1) copies of T^N−I and one of K.

## Archive bridge and scope

[Clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) is the motivating distinction, but the new split comes from the marked cyclic-window relation. The local horizontal shift z+z^(-1) is exactly the Rule-90 stencil over F₂; the strip recurrence is second order in the layer index, not Gilbreath's unsigned first-order update. The identical-mod-2 pair is a control for the practice of keeping an integral sidecar alongside a binary phase tape. It supplies no estimate on consecutive primes or on the anchored Gilbreath edge.
