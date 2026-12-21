# Paley conference pairs cancel the quadratic slab mode optimally among uniform starts

2026-12-21. Continues [Euler's Hadamard-budget theorem](https://github.com/eliottcassidy2000/math/commit/826495ab9e524f7acfc2f70e3038ff1c230fa6ff) and [the all-time biased profile](https://github.com/eliottcassidy2000/math/commit/14dc67ad855ec3f60de775b6f833957bf7b65a80). We change the initial law, not the matching kernel.

Let n=2m≡2 mod4, n≥6. Opposition states are balanced spins v∈{±1}^n, up to global negation. A weighted law w_i on distinct opposition pairs kills the quadratic Johnson layer iff Σ w_i v_i v_i^T = n/(n−1) P, where P=I−J/n is projection off the all-ones direction (Euler's criterion). Odd layers already die by opposition.

**Weighted lower bound.** Distinct balanced spins have inner product ≡2 mod4, hence absolute inner product≥2. Put u_i=v_i/√n and a=Σ w_i². Taking squared trace of the frame identity gives
 1/(n−1)=Σ_(i,j) w_i w_j (u_i·u_j)²≥a+4(1−a)/n².
Thus number s of support pairs satisfies
 s≥1/a≥(n−1)(n+2)/(n−2)=n+3+4/(n−2).
At n=6 this forces ten, and equality forces equal weights. At every n≡2 mod4≥10 it forces at least n+4, improving the rank-only n−1. It does not establish the weighted optimum beyond Petersen.

**Uniform lower bound.** If all s weights are equal, every distinct pair of labels is separated in exactly λ=s m/(n−1) of those opposition states. Integrality forces n−1|s because gcd(m,n−1)=1. For each triple of labels the three separation counts sum to an even integer (each state separates zero or two edges of its triangle). So 3λ is even; m odd forces s a multiple of 2(n−1). This extra factor-two is a literal triangle parity gluing obstruction.

## An explicit optimal uniform start

Take n=q+1 where q≡1 mod4 is an odd prime power. The symmetric Paley conference matrix has block form [0,1^T;1,Q] where Q_ab=χ(a−b) on F_q, χ quadratic character with χ(0)=0. Symmetry follows from χ(−1)=1, Q1=0, and Q²=qI−J: the diagonal sums q−1, and off-diagonal character sums −1 by the change of variable (x−a)/(x−b), covering all field values except 1. For each row r of Q choose the two spin vectors
 x_r=(1,Q_r−e_r),  y_r=(−1,Q_r+e_r).
They are ±1 and balanced. Their outer products summed over r equal
 [[2q,−2·1^T], [−2·1, 2(Q²+I)]]=2(nI−J).
Divide by s=2(n−1) to get precisely the tight frame. The opposition pairs are distinct: inner products between different r on the same side are ±2, on opposite sides of the marked coordinate are ∓2 (depending choice of representative), while the two same-r pairs have absolute inner product n−4<n. Thus 2(n−1) distinct equally weighted pairs attain the uniform lower bound for every such q. In particular n=10 has an exact 18-pair **uniform** optimum, and weighted optimum is bounded between 14 and 18.

## Exactly which next moment survives

Orient both families through the distinguished coordinate. For independent opposition draws from this frame, the absolute dot product has value n with probability 1/[2(n−1)], n−4 with that same probability, and 2 otherwise. Hence
 E_start dot^4 = [n⁴−8n³+48n²−112n+96]/(n−1).
For an independent uniform balanced draw against any fixed balanced spin, dot=4K−n for K hypergeometric (n,m,m); using E[(K)_j]=(m)_j²/(n)_j, j≤4, expansion gives
 E_uniform dot^4 = n³(3n−8)/[(n−1)(n−3)].
The excess is exactly
 (n−6)(n−2)²(n²−4n+12)/[(n−1)(n−3)].
It is zero at n=6 (all ten states, uniform) and strictly positive at every larger Paley rung. If degree four had also vanished, then all degree≤4 functions would have the uniform expectation, since degree two and odd layers already vanish. The displayed fourth comparison contradicts that. So the first surviving nonconstant layer is exactly four, whose fair eigenvalue is 3/[4m(m−1)]. The start removes the m^-t quadratic decay rate and leaves a genuine quartic one of order m^-2t. The construction uses the signed root/weight normalization, not an assumption about actual prime gaps.

This supplies both a sharp uniform construction and a separate weighted obstruction; the two must not be conflated. The conference matrix is an explicit finite-field geometry and not a claim that Hadamard matrices exist at every admissible order.

## The exact skew/symmetric 27→125 distinction

For an odd prime power q≡3 mod4 use the same Q_ab=χ(a−b), now Q^T=−Q and QQ^T=qI−J. The matrix H=[1,1^T;1,Q−I] is Hadamard: top row orthogonal to every lower row by row sum, and lower Gram J+(Q−I)(Q^T−I)=(q+1)I. Its q nonconstant rows are balanced and mutually orthogonal. Thus q distinct opposition pairs cancel the quadratic mode, attaining the rank lower bound n−1 for both weighted and uniform starts. Compare this with the symmetric q≡1 mod4 construction above, which needs exactly 2q uniform pairs by the triangle parity obstruction. This is a literal field-size distinction. At q=3 (four names), three pairs suffice; q=5 (six names) requires ten. At q=27 (28 names), 27 pairs suffice and are optimal. At q=125 (126 names), exactly 250 uniform pairs are necessary and sufficient, with arbitrary-weight support at least 130. The sign of χ(−1) changes the orthogonality geometry. This is not an assertion about Fermat primality or Moore-57 existence.
