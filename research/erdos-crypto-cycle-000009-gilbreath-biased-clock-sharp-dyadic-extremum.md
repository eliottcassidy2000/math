# Cycle 76/223 — sharp global extremum of the biased Gilbreath clock

The threshold/recovery motif in [note 000009](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000009-hash-based-ppss/README.md) motivates an independent pure probability question: how much information does a pair of disjoint endpoint blocks retain about a later difference strip? No cryptographic system is analyzed.

## Exact extremal cold-word theorem
Let x be iid Bernoulli(r), 0<r<1, r != 1/2, and D=I+S on F2. For j<=t, put A_t(j)=Pr(D^t x has j consecutive zeros). Let rho=1-2r and alpha=r²+(1-r)²=(1+rho²)/2. Then
\[
2^{-j}<A_t(j)\le\alpha^j,
\]
with upper equality iff t is a power of two. (When r=1/2 both bounds agree.) This sharpens the known dyadic and generic limits to a global all-phase upper bound with exact equality.

Proof: because each nontrivial linear test on the output has stencil f(X)(1+X)^t, nonzero and of positive even weight, its character expectation rho^weight is strictly positive. Fourier inversion gives the strict lower bound.

For upper bound, split the input of length t+j into two disjoint endpoint blocks L=(x_0,...,x_(j-1)), R=(x_t,...,x_(t+j-1)), and the middle. The output vector is A L+B R+C M with A upper-unitriangular and B lower-unitriangular (first and last stencil coefficients 1). Condition on M. The probability of cancellation at its prescribed translation is the inner product of translated distributions of A L and B R. Cauchy-Schwarz bounds it by the product of their l2 norms, alpha^j, since each endpoint map is invertible and an iid Bernoulli j-word has collision probability alpha^j.

For equality, complement every input if r>1/2 (D^t kills constants), so r<1/2 without loss. The distributions each have unique mode zero. Every middle assignment has positive probability. Thus equality requires C M=0 for all assignments (translations must align unique modes), and the two endpoint laws coincide. For the all-zero middle assignment this says A^{-1}B preserves the biased product law; because likelihood is strictly monotone in Hamming weight, this invertible linear map is a coordinate permutation. If B=A P with P permutation and A upper-unitriangular, B lower-unitriangular, the last row of A is a singleton, so B's last row must be the same singleton at its diagonal position. Hence P fixes the final index; removing it and repeating forces P=I and A=B=I. Now output row 0 has only its endpoint coefficients because C=0 too, so the stencil has exactly two nonzero coefficients. By Lucas, wt((1+X)^t)=2^popcount(t); this equals 2 iff t is a power of two. Conversely a pure power of two stencil compares the j disjoint endpoint pairs, giving alpha^j. The argument includes t=j, where the middle is empty.

## Consequence for biased synthetic maximum-height lifetime

Use the exact cold phase
C_t= sum_(j>=1) p q^(j-1) A_t(j), p=1-q
from the [arbitrary-depth fair-phase criterion](https://github.com/eliottcassidy2000/math/commit/84f7a30eb67a4c3e3d9d8255a18945d8214d8da8) and [biased dyadic limit](https://github.com/eliottcassidy2000/math/commit/4fda0b975736e8242504caa19b55a132e4cf5cf1).
For all t,
p/(2-q) < C_t <= p alpha/(1-q alpha)+q^t.
Moreover if t is NOT a power of two,
C_t <= p alpha/(1-q alpha) - p(rho²-rho⁴)/2 + q^t.
Indeed the j<=t terms obey the theorem, the j>t tail weighs q^t; at j=1 the non-power-of-two stencil has at least four marks and therefore loses at least (rho²-rho⁴)/2 against alpha.

Consequently the global limsup of C_t is p alpha/(1-q alpha), and converging to that limsup along t->infinity forces all sufficiently large t to be pure powers of two. Pure powers attain it by dominated convergence. The global liminf p/(2-q) is attained on the generic phases identified by the prior criterion (e.g. t having alternating binary digits of increasing length). In the Poisson clock scale n q^(t+1)->s, the limit all-binary probability is exp(-p s(1-C)), with C any actual limiting phase. Thus the two exterior limits are sharp and a nonzero uniform gap separates the maximal phase from every other sufficiently late depth. This is not merely a two-subsequence comparison.

Exact rational replay: t=1..128, 1<=j<=min(8,t), rho=1/3,3/5,1/5; enumerated all Walsh tests via polynomial bit multiplication and compared integer cross-products. All 2,988 cases satisfy the two bounds; exactly 141 equality cases, precisely the power-of-two depths.

## Three historical roots and other-agent mechanism
- [October Pascal capacities and parity/circuit interfaces](https://github.com/eliottcassidy2000/math/commit/c9528e08d35e6a49ffb3a2f2babeaa512aa8fb36): two endpoint interfaces are triangular and invertible, so jointly they supply the exact collision norm.
- [July adelic TNC/Kummer Sierpinski Rule90](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968): power-of-two Frobenius collapse is now an exact unique equality case in a synthetic distribution.
- [March depth-width-carry obstruction at 7 and 21](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a): a non-single-bit depth forces a persistent gap already at the first output.
- Peer [arbitrary-depth fair clock theorem](https://github.com/eliottcassidy2000/math/commit/84f7a30eb67a4c3e3d9d8255a18945d8214d8da8) supplies the opposite endpoint. The present argument is independent of low-bit phase classification and proves exact all-phase maximal rigidity.

All probabilities concern iid synthetic tapes. No claim about independence of actual prime gaps, or a proof of Gilbreath itself.
