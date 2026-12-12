# A linear visible block cap forces exponential mass for moment aliases

[Euler's small-block heat alias construction](https://github.com/eliottcassidy2000/abstract-structures/commit/25e6c53bd6af84baa67039d45f4d4cde140f1dfe) keeps the largest block O(R) while matching degrees 0 through R with at most exponential visible mass. The latter is unavoidable under a linear block cap. The lower bound is entirely arithmetic: it applies even without the heat alias constraint, and permits arbitrary mixed visible conductors.

Let c be a nonzero integer signed multiplicity vector on integer sizes in an interval of diameter N. Suppose its moments through R vanish. Necessarily N≥R+1. Put

    δ = product_(j=0)^R (N−j)/(N+j+1).

Then
```
||c||₁ ≥ sqrt((1−δ)/δ),
δ ≤ exp(−(R+1)^2/(N+R+1)).
```
If N≤C R for fixed C, each of two signatures with equal count has at least (1/2)exp(R/(2(C+1)) + O_C(1)) blocks, hence at least that much visible mass. This matches the exponential scale of Euler's upper bound at a sufficiently generous linear cap. It does not pin down the exponential constant. For a fixed reduced conductor k one can first divide every block size by k to improve N.

## Endpoint Christoffel kernel

Translate the least differing size to 0 and set unused multiplicities to zero, preserving every moment by the binomial theorem. By integrality |c_0|≥1. On the grid {0,…,N}, let V be the matrix evaluating the monomial basis of polynomials of degree at most R; let M=VᵀV. The orthogonal projection P onto its column space has endpoint value K=P_(00). By the rank-one determinant identity,

    1−K = det(M−e eᵀ)/det(M),

where e=(1,0,…,0)^T is the monomial row at 0. The deleted-grid Gram determinant equals the Gram determinant on {0,…,N−1}, since translation acts on monomials by a triangular determinant-one basis change.

Let Q(i)=P_(i0)/K. Then Q has degree at most R on the grid, Q(0)=1, and idempotence gives Σ_(i>0) Q(i)^2=(1−K)/K. Since Σ c_i Q(i)=0, Cauchy–Schwarz gives ||c||₁≥||c_{i>0}||₂≥sqrt(K/(1−K)). It remains to compute 1−K.

## Exact grid Gram ratio

For j≥0 the degree-j monic orthogonal polynomial on {0,…,N} is

    p_j(x) = Δ^j [ x falling j · (x−N−1) falling j ] / ((2j)!/j!).

Its numerator is monic after the displayed division by the j-th forward-difference leading coefficient. To check orthogonality, sum Δ^j F_j against a polynomial q of degree <j. The endpoint zeros of F_j at 0,…,j−1 and N+1,…,N+j permit moving the differences onto q, giving (−1)^j Σ_(y=j)^N F_j(y) ∇^j q(y)=0. At q=p_j the last difference is j!, giving squared norm

    h_j(N) = (N+j+1)! / [(2j+1)(N−j)! binom(2j,j)^2].

Indeed (−1)^j F_j(y)=(j!)² binom(y,j) binom(N+j−y,j), whose sum is (j!)² binom(N+j+1,2j+1). Orthogonalizing monic polynomials has unit triangular determinant, so the Gram determinant is the product of these norms. Their consecutive-grid ratio is h_j(N−1)/h_j(N)=(N−j)/(N+j+1). This gives 1−K=δ exactly.

Finally log δ≤−Σ_(j=0)^R (2j+1)/(N+j+1)≤−(R+1)^2/(N+R+1). At equal count the two positive streams of the signed multiplicity difference each have ||c||₁/2 entries, and any overlap that was canceled only increases their actual counts. This transfers the grid bound to visible mass.

The obstruction comes from detecting one marked endpoint with a polynomial that is small on every other permitted size, not merely from the Vandermonde rank count. It makes block size versus visible mass a genuine quantitative tradeoff even when phase and filter geometry are left unrestricted.
