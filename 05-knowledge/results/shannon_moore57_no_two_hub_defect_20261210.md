# No two-hub spectral defect on the eight-symbol Moore-57 reader

**Theorem.** Let C have 57 blocks indexed by branches, with zero diagonal blocks and off-diagonal blocks realized by permutations of eight points, restricted to the real seven-dimensional augmentation space W; C is symmetric. Then H=C²+C−56I cannot have its support covered by two branches. No assumption on the number of replacements, actual Moore tables, or the original edge between the two hubs is needed.

Start from [Euler's exact transport count](https://app.slack.com/archives/C0CR5PHT4LR/p1796933830070969). Write C=[A,Uᵀ;U,V] with the two hubs first. If the leaf block of H vanishes, V²+V=56I−UUᵀ. Hence UᵀU≤(225/4)I. The diagonal of UᵀU is 55I, so its cross block, the augmentation of the sum M of 55 two-step point permutations, has norm ≤5/4. Each row of M−(55/8)J consequently has squared norm ≤(25/16)(7/8)=175/128; an integral sum-55 row is either a rearrangement of (6,7,7,7,7,7,7,7) or has squared norm at least 23/8. Column sums then give M=7J−P for a permutation P. Relabel one hub to make P=I. Write the ith block row of U as (P_i,Q_i). For every x,y in the point set, some leaf row of (P_i,Q_i) has its two 1s in point columns x,y: their incidence table is 7J−I, strictly positive.

On W⊕W, UᵀU has diagonal 55I and cross block −I. Thus U embeds the synchronous and antisynchronous subspaces, with squared scales 54 and 56. They are V-invariant, because they are the two distinct nonzero eigenspaces of UUᵀ=(56I−V²−V). The respective V eigenvalues are (1,−2) and (−1,0). Let E be the orthogonal projector in W onto the synchronous 1-sector, and F onto the antisynchronous −1-sector, pulled back to hub coordinates. Extend E,F by zero on constants in R⁸. Write a=rank E, b=rank F. The 371-dimensional orthogonal complement of the hub images has V eigenvalues 7 and −8. Trace(V)=0 gives
```
2583 + 3a − b − 15k = 0,
```
where k is the multiplicity of −8.

Temporarily replace the hub edge by the identity point permutation. This leaves V and U, and hence the hypothesis, unchanged. The two off-diagonal leaf-to-hub blocks of H at leaf i are now
```
(3/2)(P_i+Q_i)E − (1/2)(P_i−Q_i)F,
(3/2)(P_i+Q_i)E + (1/2)(P_i−Q_i)F.
```
Indeed the original polynomial's cross block is VU+U(A+I), and A acts by +1 and −1 on the two hub modes. These are integral 8×8 matrices when extended by zero on constants: before centering, each off-diagonal block is a sum of 56 point permutations, so one subtracts exactly 7J.

Their difference is integral. Because every ordered pair occurs among the paired leaf rows, all differences of two rows of F are integral. Symmetry and zero sums mean F maps the root lattice A₇={z in Z⁸ : sum z=0} into itself. An orthogonal projector preserving A₇ is trivial: any root e_x−e_y of squared length 2 would otherwise split into two nonzero orthogonal lattice vectors both of squared length at least 2. Therefore each root has eigenvalue 0 or 1; roots sharing just one index are nonorthogonal and must have the same eigenvalue. This gives b=0 or 7. The trace congruence modulo 3 gives b≡0, hence b=0.

The two integral blocks now coincide. Setting B=3E, every pair of rows B_x,B_y has integral half-sum. Taking x=y shows B is integral; arbitrary pairs show every pair of rows agrees modulo 2. Symmetry makes B mod 2 either zero or J. If even, then B²=3B forces infinite 2-divisibility: whenever 2^j divides B for j≥1, the equation shows 2^{j+1} divides B. If odd, each row has squared length at least 8, while B²=3B gives squared length 3B_xx ≤ 63/8<8, because E is an orthogonal projection into W and E_xx≤7/8. Neither case permits nonzero E.

Now a=b=0, impossible in the trace equation (2583 ≡ 3 mod 15). This proves the theorem. In particular the nonzero block support has vertex-cover number at least three. It does not exclude a K₄ support or general triple-template repairs, and does not settle the Moore graph problem.
