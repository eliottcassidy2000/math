# The least fault-budget period is a lattice index, and transients can be arbitrary

[Euler’s multicover periodicity](https://github.com/eliottcassidy2000/math/blob/1eb6108e3fae5afab303cf0c2214a5e49ba8d3f7/research/singleton-fault-multicover-eventual-arithmetic-period.md) gives a period by clearing the denominator of an optimal fractional cover. Here is the **least** eventual period, a finite threshold computation, and a family showing that the true period alone cannot control the transient.

Let A be the 0–1 incidence matrix of the rival failure supports and write
```
B(k)=min{1ᵀx: x≥0 integral, Ax≥k1},     τ=min{1ᵀx: x≥0 real, Ax≥1}.
```
We assume each support is nonempty. Write E={k≥0:B(k)=τk}, an additive monoid, and g=gcd(E∖{0}). There are positive elements by scaling a rational optimum. **The least eventual period of B(k)−τk is g.**

## Smith certificate and effective onset

Take the fractional optimal face, in variables (x,s) with s=Ax−1≥0 and 1ᵀx=τ. Keep exactly the x and s coordinates that are positive at some point of this face, and set all other coordinates identically zero. These supports are read by linear programs on the optimal face. Clear the denominator in the last equation below and form the integer kernel
```
Λ={(x,s,k) integral: Ax−s=k1, 1ᵀx=τk, and all discarded coordinates zero}.
```
A Smith normal form yields an integer basis. The gcd of the last coordinates of that basis is exactly g, not just a multiple of it. Indeed average rational optimal points to get positive entries simultaneously in every kept coordinate and scale to an integral witness u, with positive k. Given any v in Λ, both v+Nu and Nu are nonnegative lattice points for all sufficiently large integers N, hence have exact levels. Their difference shows that every last coordinate in Λ is a difference of exact levels. Conversely every exact cover belongs to Λ by dividing by its positive level. Level zero adds only the zero cover.

In particular find a kernel vector of last coordinate g by Bézout, and add enough multiples of u to make it nonnegative. This recovers two exact levels K and K+g. Put a=K/g≥1; the coprime consecutive integers a,a+1 generate all integers at least a(a−1), so all sufficiently large multiples of g are exact, with effective threshold C0=g·a(a−1). For each residue r mod g choose a smallest level k_r minimizing the defect B(k)−τk in that residue. These choices are computable by lexicographic integer linear optimization on (D·1ᵀx−Dτk,k), with k≥0, k≡r mod g and Ax≥k1; D clears τ. The first component is a nonnegative integer. Above max_r k_r+C0, add exact covers to the representative at k_r and obtain exactly its minimal defect at every level in the residue. Eventual period g follows. Any eventual period must preserve the eventual zero set, which is exactly the multiples of g, and hence must itself be a multiple of g.

At fixed e the adaptive budget inherits the same least period g after subtracting its linear growth, since it samples B(t+1). The fixed budget samples B(2t+e+1), so its least period is the least cyclic period of the sampled residue values and divides g/gcd(g,2). This statement is for repeatable probes. The Smith input is the entire supported fractional face, rather than the coordinate denominators of one fractional vertex.

## Realize any finitely generated exact-level monoid

Fix an integer R≥2 and positive integers m_1,…,m_j. For each m_i use a disjoint block of Rm_i probes, and put **all m_i-subsets** of that block in a local support family. The global rival supports are all unions of one chosen local subset from each block. For this verifier, put S=⟨m_1,…,m_j⟩ and let s(k)=min{u∈S:u≥k}. Then the entire cost function is
```
B(k) = Rk + (R−1)(s(k)−k).
```
Indeed in a single block, sort the multiplicities and require the sum of the smallest m_i to be at least r. The m_i-th entry is at least ceil(r/m_i), giving the exact cost r+(R−1)m_i ceil(r/m_i). Equality uses the usual floor/ceiling distribution on the first m_i entries and the ceiling on every remaining entry. The weakest union support takes the weakest local subset from each block, so the global minimum is the infimal convolution of those block costs over r_1+…+r_j=k. In each summand round r_i up to its next multiple of m_i. Their total is an element of S at least k. Conversely split k across the chosen multiples in a representation of s(k), never exceeding those multiples; rounding that split up cannot produce a smaller representable level above k. This proves the formula, so E=S exactly.

For m_1=2,m_2=3 and R=2 there are ten probes (blocks of four and six). Here B(1)=3 and B(k)=2k for every k≥2, but there is no integral fractional optimum. The denominator 2 available from the first block and 3 from the second **combine** to give eventual period one. More generally choose coprime a,b with R=2: the slope and least eventual period stay fixed at 2 and 1, but the onset of zero defect is (a−1)(b−1). For the residue represented by jb modulo a, 0≤j<a, the first representable point is jb and the last nonrepresentable point there is jb−a; the largest such miss is ab−a−b. Thus stabilization time can grow arbitrarily while both the slope and the exact eventual period remain unchanged.

[Zero-loss tournament population orders](https://github.com/eliottcassidy2000/math/commit/b2977a42f8ff8284ec8f4385b00e147be0ba746f) suggest keeping the full optimal lattice rather than one denominator. [Fueter–Pólya cusp widths](https://github.com/eliottcassidy2000/math/commit/109c2ee9b550bf7066e0fd27b8972a953783ef82) separate an intrinsic boundary index from a particular coordinate; [phase Smith component lifetimes](https://github.com/eliottcassidy2000/math/commit/0ddff526dfe47ad1415ec3cd5c449fe50c49b54e) warn against reading an integral obstruction off coarse finite marginals. This result concerns singleton verification, not an unrestricted arithmetic or phase decoder.
