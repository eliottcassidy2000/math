# Two Young staircases, two products, and the rank-36 line algebra

This extends [the staircase and forest result](STAIRCASE-FOREST-FIVE-RANKS.md). All binary arithmetic below is in F2 unless noted. “Square” means matrix squaring in the algebra sections, not a sum-of-squares shell.

## 1. Fill the board without confusing three identifications

Label the spine 0→1→⋯→n, and number square rows and columns 1,…,n. For i<j read the upper entry A_ij and its transposed lower partner A_ji as two independent orientation bits of the chord (i−1,j). The diagonal entry A_ii can carry the shared spine arc (i−1,i). This is the exact slot identity n²=T_(n−1)+(T_(n−1)+n), also the partition behind paired tetrahedral increments when n is even. Arbitrary diagonal bits are legitimate data on the board. If interpreted as actual arc directions, only a uniformly forward or uniformly reverse diagonal makes that marked order a directed Hamilton path, in its corresponding convention. Otherwise treat them as soldering marks, not fixed directed path data.

The two tilings are identical iff A=A^T. They are joined by an actual complement line iff A+A^T=K=J+I. At n≥2 these sets are disjoint: a line whose endpoints project to the same tournament isomorphism class is not a fixed tiling and need not have a symmetric matrix. There are 2^(2m+n) arbitrary boards, 2^(m+n) identity boards and the same number of complement-line boards (m=binom(n,2)). For line boards transpose reverses the endpoint order.

Let R reverse the n slots and ρ(A)=R A^T R. The involution on upper tiling entries is reflection (i,j)↦(n+1−j,n+1−i). Thus at a line, blue means off-diagonal invariance under ρ; black means failure of that condition. Treat diagonal reflection as a separate condition.

The endpoint-sensitive product is composition (u,v,d)*(v,w,e)=(u,w,d+e), with exact tiling equality at the middle; otherwise there is no composition. Ignoring d, these are matrix units indexed by the entire tiling set, size 2^m, not the n physical slot indices. Two complement-line steps always give a tiling identity. If only the isomorphism class of v is kept, the product may introduce false paths. Ordinary n×n matrix multiplication instead glues on the physical slots; even on valid lines its square need not be a tiling identity.

## 2. A diagonal guard for the physical-slot product

For a line A let r=A 1 and K=J+I= A+A^T. Direct expansion of (A+K)^2 gives
A²+(A²)^T=K+r 1^T+1 r^T.
Indeed, A^T1=r+(n−1)1 and K²=I+nJ. Therefore a line survives a square **exactly when the row parity is constant**. The defects are precisely the crossing pairs of the cut between the two row-parity classes. If there are a odd rows, exactly a(n−a) opposite-chord pairs turn from complementary to equal. Every pair of complementary tilings admits exactly two diagonals that avoid this, one per constant parity α; for fixed α use A_ii=α+sum_(j≠i) A_ij. The two diagonals complement each other. If the spine bits really must all be forward, no repair by arbitrary diagonal is available; the off-diagonal row parities must already be constant. On a normalized board, the guard is inherited by every matrix power; the *line* condition is inherited by every iterated square.

If a normalized line is blue, the off-diagonals of ρ(A) match those of A, and the row parities show ρ(A)=A+(n−1)I. The operation ρ reverses products and therefore commutes with powers. Since characteristic two makes (A+I)^2=A²+I, squaring preserves blue even when the repaired diagonal is anti-palindromic (even n). Black can become blue. On row-even normalized boards, a full labelled census gives:

| Board n | line tilings | blue | black→blue on squaring | fixed by squaring (all colors) |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 8 | 4 | 0 | 6 |
| 4 | 64 | 16 | 0 | 24 |
| 5 | 1024 | 64 | 32 | 120 |
| 6 | 32768 | 512 | 896 | 960 |

The row-odd census is the same, because A↦A+I commutes with squaring and does not change the off-diagonal tilings.

## 3. Which polynomials preserve every guarded line?

Put B=A²+A. For a normalized line, B is symmetric, B1=0 and B commutes with both A and K. Every polynomial f(X) in F2[X] has a unique expression
f(X)=g(X²+X)+X h(X²+X).
Existence follows by reducing X² to X+(X²+X) and uniqueness by degrees (even versus odd highest degrees). Substitution gives
f(A)+f(A)^T=K h(B).
In particular the cube is a line iff A²=A, since its defect is K B=B. The polynomial preserves the line for **every size and every normalized A** iff h=1, equivalently f(X)+f(X+1)=1. Sufficiency is the displayed formula. For necessity, if h≠1 choose z in a finite extension of F2 with h(z²+z)≠1; the nonzero polynomial h(X²+X)+1 has finitely many roots. On the alternating sum-zero subspace W of an odd-dimensional dot space take a symplectic decomposition and define A|W=diag(D,I+D^T), where D represents multiplication by z. This satisfies A+A^T=I on W relative to the symplectic pairing. Extend by zero on the all-ones direction. In physical coordinates this is a normalized line since K is the identity on W and zero on the all-ones direction. Now h(B) is not the identity on W. For monomials X^k, k>0, the criterion holds exactly when k is a power of 2 by the binary expansion of k (or factor out its exact 2-part and use the leading odd binomial coefficient of the remaining power).

## 4. The 960 fixed rank-36 boards and the reciprocity context

Idempotence is a genuine fixed board of the slot-square map, not a tilt endpoint fixed by its line flip. Robert J. Kingan called the column-even matrices adjusted tournament matrices and proved that idempotence is equivalent to their minimum rank; see [his paper](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/D6078AB1D105F069CE13B0A0C30B87FC/S0008439500018051a.pdf/tournaments_and_ideal_class_groups.pdf). They arise by quadratic reciprocity from a list of distinct primes 3 mod 4. The distinction between row and column uniformity is harmless here: for n even column-even means row-odd, and for n odd it means row-even. The prime construction views A as an adjusted adjacency on n slots; our two sides view the same A as presentations on n+1 vertices. Do not conflate those tournaments.

For n=2r, the bilinear form with matrix K is alternating and nondegenerate. If A is idempotent, its image and kernel are complementary Lagrangians for K: for x,y in the same eigenspace, x^T(A+A^T)y=0. The row condition places the all-ones vector in its α eigenspace. Conversely, project onto a Lagrangian along a complementary one, with the all-ones vector in the specified eigenspace. That eigenspace lies in its K-orthogonal hyperplane, the sum-zero hyperplane. Consequently for a pair across eigenspaces the dot form equals the K form, since at least one sum is zero. On same-eigenspace pairs both K and the polar expression A+A^T vanish. These identities prove A+A^T=K and establish the bijection. There are ∏_(i=1)^(r−1)(2^i+1) choices for the Lagrangian containing 1, by quotienting 1-perpendicular by 1. In dimension 2s the Lagrangian count ∏_(i=1)^s(2^i+1) follows by counting a Lagrangian with a chosen nonzero member in two orders. For any fixed Lagrangian, complementary ones are symmetric r×r graphs over a chosen dual Lagrangian, hence there are 2^(r(r+1)/2) of them. At n=6 this gives 3·5·64=960 per parity. At odd n=2r+1 the same argument applies on W=1-perpendicular, with no marked line there, giving ∏_(i=1)^r(2^i+1) times 2^(r(r+1)/2) per parity. The “6” supplies a 36-cell square and a six-dimensional symplectic space on slots, not a 36-dimensional one.

Census recipe: run t over all m-bit strings, use t above the diagonal and its complement below, complete to row parity zero, square by XORing the rows selected by each row of A. Compare off-diagonal anti-transpose for the two colors and compare A² to A for fixed points. This is an independent finite check of the n=6 count.
