# Phase cancellation is not free gluing: exact binary shadow and lift count

The [eight-phase table result](https://github.com/eliottcassidy2000/math/blob/cea8ea01dcc19773ec59c96f45488413c27d923e/research/fermat-offset-bott-eight-gauss-phase-and-marked-prime-obstruction.md) proves that Q on A=(Z/4)^N, Q(x)=Σp_i x_i²/8 with p_i odd, has a metabolizer iff Σp_i=0 mod 8. This note classifies the invariant factors of *all* possible gluings and counts the distinct lifts of each binary shadow. No identification with topological Bott periodicity is used.

Suppose N=2m>0 and Σp_i=0 mod 8. Let a (resp. b) count labels 1 (resp. 3) mod 4. Then a−b is 0 or 4 mod 8. A **free** metabolizer (Z/4)^m exists iff a−b=0 mod 8. More generally the possible types are (Z/4)^r × (Z/2)^(N−2r) for each r from 1 to m, except that the maximum is m−1 in the 4 mod 8 case. Thus (1,1,1,5) has phase one, but its best lift is Z/4 × (Z/2)^2, never (Z/4)^2.

## Shadow condition and lift count

For a metabolizer L put C=L mod 2. Its annihilator identity L=L^⊥ gives L∩2A=2C^⊥, with binary perpendicular for the dot product. The vanishing of Q on the latter forces C^⊥ to consist of even-weight vectors, i.e. the all-ones vector lies in C. Also the mod-four shadow q₄(c)=Σp_i c_i mod 4 vanishes on C, since any lift has x_i²≡c_i mod 4. Vanishing makes C self-orthogonal: q₄(c+c′)−q₄(c)−q₄(c′)=2(c·c′) mod 4.

Conversely take any binary r-space C containing 1 and annihilating q₄, with basis b₁=1,b₂,…,b_r. Use the binary 0/1 representatives, and seek lifts b_i+2z_i. For i≠j pairings impose
```
Y_ij+Y_ji = (Σ p_k b_ik b_jk)/2 mod 2,  Y_ij=z_i·b_j.
```
Their right sides are integers by self-orthogonality. Quadratic vanishing imposes Y_i1+Y_ii=(Σ p_k b_ik)/4 mod 2. For i=1 the latter is automatic by the phase hypothesis; for i>1 it fixes the diagonal after off-diagonal entries are chosen. These r(r−1)/2+r−1 constraints are independent. Each row of pairings Y_i is realizable because the b_j are independent. The lifts together with 2C^⊥ generate an isotropic subgroup of order 2^N: the binary image has size 2^r and the kernel is 2C^⊥ of size 2^(N−r). The resulting type has r cyclic order-four factors and the stated remaining order-two factors. Conversely every L with this shadow arises this way. There are 2^[rN−r(r−1)/2−r+1] choices of lifts before identifying the subgroup, and each L is counted 2^[r(N−r)] times by independent choices in the kernel. Thus **exactly 2^[1+r(r−1)/2] distinct metabolizers lift each permissible binary shadow of rank r**.

## Free-cut obstruction and attainability

A free L has a self-dual C. The normalized binary Gauss sum of i^q₄ is ζ₈^(a−b), by product of the one-site sums (1+i)/√2 and (1−i)/√2. If a self-dual q₄-isotropic C exists, the same coset-cancellation argument makes this phase one. Thus free gluing needs a−b=0 mod 8, stronger than the original summed p_i phase.

For construction cancel opposite mod-four labels in pairs, keeping binary 11 in each such pair. In the remaining single-sign coordinates, partition into groups of eight, plus four leftovers if a−b=4 mod 8. On each group of eight take the four-dimensional code of evaluations of all affine functions on F₂³; every weight is 0,4,8, so q₄ vanishes and the all-ones vector is present. On four leftovers take just the all-ones bit-vector. The direct sum has maximal possible rank m or m−1 as appropriate; each smaller positive rank is attainable by taking a subspace containing 1. For eight identical labels this recovers the rank-four feature of the conference-matrix construction. For the four mixed labels above the binary obstruction leaves two honest order-two factors even though every total phase test has already canceled.
