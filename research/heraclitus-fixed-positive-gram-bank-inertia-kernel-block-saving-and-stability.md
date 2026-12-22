# Fixed positive Gram tomography: explicit inertia-kernel savings and quantitative separation

2026-12-22. Complements [Erdős's adaptive/offline finite-list and corruption theorem](https://github.com/eliottcassidy2000/math/blob/50fc9f4aa944b45e29c5845fc0c1b28312852d59/research/erdos-mixed-positive-gram-tomography-exact-all-rank-adaptive-budget.md) and [Hadamard's anchored bank](https://github.com/eliottcassidy2000/math/blob/654f1ba3ceb3e439525455ac97c7f9d4de604f/research/hadamard-fixed-anchored-mixed-phase-bank.md) (the latter commit is the authoritative anchor-bank source). In the abstract real Gram intensity oracle, the new result is a deliberately nongeneric *fixed* kernel that saves reads in the near-full-rank regime where generic dimension bounds give every entry. This result is not a noncommuting path-mass implementation.

Let X_d be the real PSD diagonal-one m×m matrices of rank <=d, M=binom(m,2), and probe Q_w(G)=w^TGw for strictly positive weights in arbitrary fixed nonempty open intervals, with at most one coordinate held fixed positive. For d=m or m−1, the exact fixed noiseless cost is M (and exactly M+2E+F with E unflagged wrong reports and F flagged erasures). For 2<=d<=m−2, put b=d+2, k=floor(m/b). There is a uniform stable fixed bank of M−k probes, and a bank of M−k+2E+F tolerating arbitrary E wrong and F erased probes as well as bounded errors in the remaining values. This upper bound is not claimed optimal in general. It can be combined with generic and anchored upper bounds by taking the minimum.

## 1. Fixed obstruction at rank m−1

Any bank of fewer than M linear probes has a nonzero zero-diagonal symmetric matrix H in its kernel. It is traceless and indefinite. The line I+sH hits the elliptope boundary at a finite positive and finite negative s. Its two distinct endpoints are PSD diagonal-one matrices of rank <=m−1 with identical reports. This rules out every fixed weight bank, even allowing arbitrary linear probes. For corruption choose any subset of at most M−1 reports to be common; outside it split E inconsistencies each, and erase F named sites, so a bank of M+2E+F−1 cannot distinguish. Conversely generic positive rows have every M-row subset linearly independent in the M zero-diagonal coordinates (the quadratic evaluation is nonzero on any allowed weight box). Standard minimum-distance linear decoding attains. Rank m has the same lower bound, or use an interior ball.

## 2. A fixed invisible kernel with the WRONG inertia to be an admissible difference

Split kb coordinates into k disjoint blocks of size b=d+2; leave any remainder free. On block j choose sign vector s=(1,...,1,−1), positive diagonal D_j, and put
    H_j = D_j (s s^T − I_b) D_j
extended by zero outside that block. Every H_j has diagonal zero and inertia (1,d+1); any nonzero element of their span K has at least d+1 positive OR negative eigenvalues, since some block is nonzero and the blocks are orthogonal. But a difference of two rank<=d PSD matrices has both positive and negative index <=d: on the kernel of the first PSD matrix it is nonpositive, and similarly opposite. Thus K meets the admissible difference cone only at zero. No generic secant argument is needed.

To realize K exactly as the probe nullspace, require w^T H_j w=0 simultaneously. Write a_i=(D_j)_(ii) w_i in the block. The equation is
    a_b = (Σ_(1<=i<l<b) a_i a_l)/(Σ_(i<b) a_i),
positive whenever all a_i are positive. In each block put the fixed coordinate, if any, among the first b−1. Choose a positive target w in the specified intervals (and the prescribed fixed weight). Choose D so the first b−1 scaled values are equal and the last scaled value is (b−2)/2 times them. Thus a nonempty relatively open patch of this rational graph lies within the allowed box.

**Span test.** Show that evaluations w↦(w_i w_j)_(i<j) on the product of these patches span exactly K^perp in the zero-diagonal coefficient space. A quadratic polynomial vanishing there is in the linear span of the block equations. To see it, fix every variable outside one block. In that block the defining polynomial is S a_b−P, S=Σ_(i<b)a_i, P=Σ_(i<l<b)a_i a_l. It is irreducible since S and P are coprime: for unfixed first coordinates take (1,−1,0,...) on S=0; with a fixed positive first coordinate c, set another to −c and the rest zero. P is nonzero there. The substitution a_b=P/S makes the vanishing quadratic a polynomial identity on an open set, so it is divisible by S a_b−P. As both are degree <=2, the quotient is a constant in the block variables. Its coefficient is independent of the other variables, by comparing any monomial a_i a_b with i freely variable (only the intra-block quadratic contributes). Subtract that constant block equation. Iterate blocks; the remaining expression is affine-linear in each block separately (no mixed products within a block), and each open patch has full affine span, again by irreducibility of its quadratic equation. Thus separate affine-linear extension from each patch forces the remaining polynomial to vanish identically. Coordinates outside the blocks vary on open intervals. The one fixed positive coordinate does not cause a loss: dehomogenization of a homogeneous zero-diagonal quadratic is injective because its remaining quadratic and linear monomials encode all coefficients. This proves the claimed span.

Select M−k independent probe functionals from these patches. Their kernel is K. The bank is exact on the admissible Gram matrices by inertia. In fact any finite desired number of rows can be taken so every M−k-row subset spans K^perp: at each choice avoid the finitely many previously generated proper subspaces, whose pullbacks have empty interior on the connected analytic product patch by the span test. This proves the corruption and erasure upper bound. It applies even when one allowed weight is fixed positive.

## 3. Stable separation (no small sine factor or generic phases assumed)

Equip zero-diagonal matrices with Frobenius norm. Let P be the orthogonal projector onto K and ℒ the bank's linear measurement operator X↦(w_i^T X w_i)_i. Let σ>0 be its smallest singular value on K^perp. Write H=PX=Σ a_j H_j, where X is the difference of admissible Grams. Put c=min_j min diag(D_j)^2>0 and C=(Σ ||H_j||_F²)^(1/2). Some block with max |a_j| contributes d+1 eigenvalues of one sign, each magnitude ≥c max|a_j|. This last bound follows by the minmax principle for the congruence (restrict to the preimage of the negative eigenspace of s s^T−I). Weyl and the inertia bound on X give
    ||X−H||_F >= c max|a_j|,
    ||H||_F <= C max|a_j|,
hence
    ||X||_F <= (1+C/c) ||ℒ X||_2 / σ.
This is a global Lipschitz inverse on the difference set. For the redundant error model take the minimum σ across the finitely many M−k-row subbanks. Two admissible candidate Grams consistent with the same report within ε on all but E unflagged errors and F erased sites share at least M−k accurate sites, hence differ by at most (1+C/c)·2ε sqrt(M−k)/σ_min. This quantifies the cost beyond exact-real readings and remains valid at rank drops.

## 4. Explicit strictly positive five-read rank-two example on four vertices

Take D=I and s=(1,1,1,−1). The following weights all satisfy the block equation:
    (3,3,3,3)
    (4,4,8,5)
    (5,5,15,7)
    (4,8,4,5)
    (5,10,10,8).
In off-diagonal order 12,13,14,23,24,34, the product rows are
    9,9,9,9,9,9
    16,32,20,32,20,40
    25,75,35,75,35,105
    32,16,20,32,40,20
    50,50,40,100,80,80.
Their six maximal minors have respective values 129600,−129600,−129600,−129600,−129600,129600 (exact integer Laplace evaluation). Hence the kernel is precisely the off-diagonal signature vector (1,1,−1,1,−1,−1), inertia (1,3). Five fixed reads suffice versus six generic full-entry reads, and the adaptive optimum is four. The exact fixed optimum at rank two on four vertices is not settled by this bound.

## Archive splices
- [Balanced clock signed projector repair](https://github.com/eliottcassidy2000/math/commit/3e24783387e270e12a9c9dd7ec1b0a8dc950da5c) preserves strict positivity by tracking actual negative signs; here signed null quadrics are selected to have strictly positive weight patches.
- [90-site Moore packet signed Gram](https://github.com/eliottcassidy2000/math/commit/b5e18a762bf5725b0e0972831d57a312e0722dec) distinguishes a marked Gram via a structured spectral decomposition rather than only support counts. Here signed clique blocks put the forbidden inertia into the actual kernel.
- [Nested-grid cubic sign comparison](https://github.com/eliottcassidy2000/math/commit/bfc75720f3542ba544fd6c0e604ea37810543898) retains one genuinely deciding sign per component. Here the independent blocks of invisible signs are intentionally all forbidden as admissible Gram differences.

No assertion of unrestricted fixed-bank optimality below rank m−1, nor of an actual noncommuting theta-network mass realization.
