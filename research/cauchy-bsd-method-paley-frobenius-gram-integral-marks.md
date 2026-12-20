# BSD method crosswalk: Paley reads, Frobenius Gram, and integral marks

## What the preprint actually does

[On the Birch and Swinnerton-Dyer Conjecture for elliptic curves over Q, v2](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture.pdf), §§1.3, 8–9, 13–16. This is a reading of the authors' argument, not an independent verification of the full preprint or its dependencies.

1. **Points to vanishing.** Translate flags of vanishing conditions using independent rational points and compare heights on a common section space. At each good prime the overlap of the local quotients contributes one factor p^(−j/2); the covariance of the two normalized Frobenius-shifted flags contributes the other, multiplied by A(p^j). The height comparison gives a lower bound before averaging; the explicit formula identifies the averaged, triangularly weighted prime-power expression with analytic rank in the limit. Neither a factor at s=1 nor a raw partial product substitutes for this step.
2. **Vanishing to points.** Keep both separate degrees fixed and vary a mixed degree q. The limiting loss in width in the specified regime is r|q|². Vary two mixed degrees in the same product to read cross terms. Chapter 9 uses simultaneous variations rather than inferring joint rank from average rank. Chapters 13–15 transfer common diagrams of marked multiplication maps, obtain suitable local returns, and extract rational points; Theorem 15.1 also needs quantitative Gram domination over the return scales to force independence. The pairwise trace register below tests a local covariance, not those global transfer, rationality, or slope hypotheses.
3. **Pythagorean bridge, not just a number match.** The congruent-number application (Corollary 16.7) concerns rational right triangles. In particular the area of a rational right triangle relates to positive rank of E_n: y²=x³−n²x for squarefree n>0. From a point with y≠0 the legs are |(x²−n²)/y| and |2nx/y|, with hypotenuse |(x²+n²)/y|; the formulas directly give area n. The 3–4–5 triangle with n=6 is produced by (12,36). This is a direct outlet for our square-sum and Pythagorean register; it does not identify a square-sum graph with the Mordell–Weil lattice.

## Exact finite interface: three Paley marks write a whole Gram matrix

Let p>3 be a good prime, p≡3 mod 4, where the cubic splits with three distinct roots r_1,r_2,r_3. This covers good p≡3 mod 4 for the congruent-number family. Orient r→x when x−r is a nonzero square. Let n_k count unmarked vertices reached by exactly k of the three marks. The trace is
```
a = n_0 − n_1 + n_2 − n_3.
```
Indeed the product of the three quadratic characters is zero at a marked vertex and is (−1)^(3−k) elsewhere. Point counting negates its sum. No claim that the induced three-vertex tournament alone determines these four counts. Given a, put T_0=2, T_1=a, T_(d+2)=a T_(d+1)−p T_d; T_d=A(p^d) for d>0. Even extension degrees need no Paley tournament of their own.

Write Γ_i for the graph X=F^iY on E_p × E_p and Γ_i^0 for its fiber-orthogonal projection. For i≤j the **negative** intersection Gram is G_ij=p^i T_(j−i). To see why, the unprojected intersection for i<j has #E(F_(p^(j−i))) distinct geometric points, each with local multiplicity p^i: in local parameters the graph difference is a p^i-th power of the graph-versus-diagonal difference, which has a simple zero. Subtracting the fibers subtracts p^i+p^j. On the diagonal the graph has self-intersection zero (its normal bundle is pulled back from the trivial tangent bundle of E), so its projected self-intersection is −2p^i. Divide row i and column i by p^(i/2) to get T_|i−j|/p^(|i−j|/2) = 2 cos((i−j)θ), exactly the correlation shape in §1.3.2. This local Gram has rank at most two no matter how many shifts are read, and rank two if shifts 0 and 1 are present. It does not count independent rational points.

## Integral refinement: equal real Gram rank does not mean equal marked lattice

Let U_0=0, U_1=1, U_(i+2)=aU_(i+1)−pU_i. In the rank-two Gram realization with basis e_0,e_1 and matrix H=[[2,a],[a,2p]], the i-th shift for i≥1 is v_i=−p U_(i−1)e_0+U_i e_1. This follows from the Frobenius recurrence, or by taking v_i as the real and imaginary coordinates of (√p exp(iθ))^i with the inner product scaled by 2. Since 4p−a²>0, the full Gram realization is positive definite on these two axes.

For a finite list of retained shifts including 0, the generated lattice is exactly Z e_0 + d Z e_1, where d=gcd of the absolute U_i at the positive retained indices (d=0 for no positive index or all zero). Subtract the e_0 component of each generator, then use Bézout. When d>0 the lattice index is d and the Gram determinant is d²(4p−a²). Its Gram Smith factors are g=gcd(2,ad) and d²(4p−a²)/g. This is an index in the two-shift **Gram lattice**, not a claimed saturation index in the Néron–Severi group.

For ordinary p, d=|U_gcd(indices)|. In fact U_n≡a^(n−1) mod p, so adjacent U's are coprime by descending the recurrence, and U_(n+m)=U_n U_(m+1)−p U_(n−1)U_m allows the Euclidean algorithm on indices; gcd(U_n,p U_(n−1))=1 for n≥1. For a=0, even positive indices give zero and odd i gives U_i=(−p)^((i−1)/2), so all-even sampling loses an axis altogether, while including an odd shift restores rank two with its computed index.

Example: marks {0,2,3} at p=7 give (n_0,n_1,n_2,n_3)=(0,3,0,1), a=−4, H determinant 12. Keep 0 and 2: rank two, index 4, determinant 192. Add shift 3: rank still two but index one since U_3=9; determinant returns to 12. For the 3–4–5 area curve E_6 at 7, the marks are {0,1,6}, a=0: the even lag matrix collapses to rank one while one odd shift restores the second axis. This collapse is purely local even though the area curve has positive rational rank.

Exact arithmetic check: all 4,204 triples {0,b,c}, 1<b<c<p, over p=7,11,19,23,31,43,47,59; 639,008 (i,j) entries for 0≤i≤j≤16 agreed with the two-axis formula, and the ordinary strong-divisibility identity was checked over the same range.

## Three reusable older moves

- [Clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md): the example above turns the distinction into an exact index for sparse Frobenius reads.
- [Missed interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md): keep true joint cross terms on the same carrier, not separate marginal estimates. More precisely the preprint's phase-odd perturbation leaves both separate degrees fixed, and the mixed moment survives; polarization must occur after these constraints are imposed on a common space.
- [Square-sum / tiling registers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tiling-slides-golden-memory-square-sum-graceful-registers.md): a fixed local transfer can realize the same matrix on physically different marked objects. Here, the exact common object is the local Frobenius Gram; the square-sum connection proper is the area-curve map above, not a graph rank equality.

A useful audit target is Proposition I.9.14 as used in §15.1: track where a common marked map, not just compatible local dimensions, is required. The fixed-prime rank-two calculation is a control case that any proposed replacement must reproduce, not a replacement for that proposition.
