# A short-window bound for the large-fraction outliers of Erdős 935(iii)

Fix block length k≥2 and η>0. Put Q(n)=∏_{0≤i<k}(n+i), and denote its powerful part B₂(Q(n)). Uniformly for 1≤H≤X and X≥2,

    #{X≤n≤X+H : B₂(Q(n))≥η Q(n)}
       ≪_(k,η) min(H+1, X^(1/5) + (H/√X)^(4/5)).

This extends [Parmenides's two-core Pell count](https://github.com/eliottcassidy2000/each-problem/blob/58d339d0a51e7896a5e3b5f052f7dc7159f14107/erdos-935/powerful-block-sharp-comparison-and-thin-exceptions.md) and [Riemann's dyadic count](./riemann-erdos935-large-fraction-two-fifths-exceptional-set.md) in two ways: it removes the logarithmic loss on a full dyadic interval and retains the length of the starting window.

As in the two-core argument only finitely many squarefree simple parts q_i are possible, uniformly in X: any prime ≥k occurring once at a site also occurs once in the block, and their product is ≤1/η. Write the first two sites as n+i=q_i a_i² b_i³, where b_i is squarefree. If both b_i≤B, there are O_(k,η)(B²) pairs of coefficients A=q₀b₀³ and D=q₁b₁³. Each pair contributes O_(k,η)(1) in [X,X+H]. Indeed the values √D y + √A x = √(n+1)+√n lie in a bounded multiplicative interval, while distinct values have ratio ≥2+√3: the ratio plus its inverse is twice the integer D y₁y₂−A x₁x₂. This includes the square AD case, where all nontrivial ratios are excluded by the same norm-one identity.

For a large core b_i>B, work at b_i≈Y. Fixing the simple part q, the sites m=q a² b³ lie in a window of length H at height comparable with X. There are two elementary counts:

* Sum by b: there are O(Y) possible b, and the interval for a has length O(H/(√X Y^(3/2))). This gives O(Y+H/√(XY)).
* Sum by a: there are O(√X/Y^(3/2)) possible positive a; for each, the interval for b has length O(HY/X), by the derivative of (m/(qa²))^(1/3). This gives O(√X/Y^(3/2)+H/√(XY)). If the a range contains no positive integer, the count is zero and the same bound holds.

The lesser floor penalty min(Y,√X/Y^(3/2)) grows geometrically up to Y=X^(1/5) and decays geometrically afterwards. Sum both terms over dyadic Y starting at B to get O(X^(1/5)+H/√(XB)). Set B=max(1,(H/√X)^(2/5)); its square is absorbed by the claimed bound. The argument needs only two adjacent sites, no abc and no independence of residue classes. For H=X the result is O(X^(2/5)); for H≤X^(3/4) the large-fraction count is O(X^(1/5)). Sparse pointwise outliers are still possible.

Archive lenses: the chord-cap row/column count asks which slice produces fewer boundary losses; the Pell rail uses multiplicative spacing rather than ambient length; the older moving sieve-window argument keeps interval length separate from its ambient scale.