# All-grade exterior orientation banks through nine slots, and a higher-Clifford physical bouquet compiler

2026-12-22. Extends [Shannon's exact triple-volume compression](https://github.com/eliottcassidy2000/math/blob/75c846a89b13cedebf361b4efb5cdc7548cff840/research/shannon-su2-wilson-orientation-octonionic-compression-nine-slots.md), [Hadamard's triangle bouquet](https://app.slack.com/archives/C0CR5PHT4LR/p1797953370041339), and [the Clifford chirality multiplicity theorem](https://github.com/eliottcassidy2000/math/blob/5fbfd6bf4f19a3cae3236107bca827daef5e4412/research/kaczynski-clifford-chiral-fibers-fixed-support-moore-graph-mondrian.md). Distinguish arbitrary linear exterior reads from one decomposable probe and from fixed named supports.

## 1. A single half-spin construction for all exterior grades

Let Q(k,n) be the smallest real output dimension of a linear map T on Λ^k R^n having no nonzero simple vector in its kernel. All simple directions can occur as the top volume of a fixed-Gram rank-k imaginary slot matrix: take small multiples of the orthonormal rows of a plane, then choose the scalar part of each unit paravector to complete its length. A map that works for all simple directions therefore resolves the two pure chiralities (and, with the compiler below, the whole multiplicity register).

Write O for the real normed octonions, n=8. Left multiplication L_v is real-linear and satisfies L_v L_v^T=L_v^T L_v=||v||² I by norm multiplicativity. On S=O⊕O form
E(v)=[[0,L_v],[-L_v^T,0]].
Then E(v)²=−||v||² I, E(v)^T=−E(v); polarizing gives the Clifford anticommutator. Each E swaps the two 8-dimensional halves S+,S−. Fix a unit spinor s in S+. For a k-vector define T_k by linear extension of the alternating Clifford product applied to s:
T_k(v_1∧...∧v_k)=(1/k!) sum_pi sgn(pi) E(v_pi(1))...E(v_pi(k))s.
For orthonormal inputs this is an orthogonal product, so ||T_k(p)||=||p|| on every simple p (use Gram-Schmidt and multilinearity). It lies in one 8-dimensional half, depending only on parity. At grade 2 the product is skew, so the output is perpendicular to s in S+, giving 7 outputs. Grade 6 follows by Hodge duality. Grade 0 and 8 have one exterior coordinate. Thus the norm-preserving simple-vector width profile on eight slots is

    k:    0 1 2 3 4 5 6 7 8
    width 1 8 7 8 8 8 7 8 1.

The grade-four construction is the new middle-grade case; no eight-dimensional normed *sedenion* multiplication is assumed. At n<8 restrict the construction and use exterior duality or the coordinate map when smaller. In particular for n=4,k=2 the map to the 3-dimensional self-dual bivectors, scaled by sqrt(2), is an isometry on simple bivectors: p wedge p=0 equates the squared norms of its two halves.

At n=9 split p=A+e∧B with both A and B simple or zero, by projection and contraction. Concatenate T_k(A),T_(k−1)(B). This preserves ||p|| exactly. In grade 4 it costs 8+8=16, and in grade 2 or 3 use the 7+8 or 8+7 construction. Duality gives the rest.

## 2. Exact all-grade table through nine

A kernel missing the simple cone embeds the determinant line of the tautological k-plane bundle over Gr(k,n) in a trivial Q-plane; consequently its w_1^Q vanishes. The height computation is due to [R.E. Stong, Cup products in Grassmannians (1982)](https://www.sciencedirect.com/science/article/pii/0166864182900128). For these small cases it is also directly certified by adding one box to Schubert partitions modulo 2 (multiplication by w_1), staying in the k-by-(n-k) rectangle. Starting at the empty partition, XOR all increments; the last nonempty layer gives the height.

The upper constructions above match the lower bounds, giving this exact table. Only k<=n/2 is shown, since the Hodge star identifies the two simple cones.

    n   Q(1,n), Q(2,n), ...
    2   2
    3   3
    4   4,3
    5   5,7
    6   6,7,8
    7   7,7,8
    8   8,7,8,8
    9   9,15,15,16

For explicit odd-coefficient Schubert witnesses beyond k=1, in successive rows n=4,...,9 use:
(2); (3,3); (4,2),(3,3,1); (5,1),(4,2,1); (6),(5,1,1),(4,2,1); (7,7),(6,6,2),(5,5,3,2). Their sizes equal the displayed width minus one. Parity of standard-tableau path counts follows either by box recursion or the hook-length formula; e.g. (5,5,3,2) has an odd number of tableaux and supplies height 15. These are finite integer certificates, not sampling. The primary Stong result supplies the topological obstruction.

For arbitrary fixed linear scalar banks and E errors, F erasures, the optimum is Q(k,n)+2E+F: append full-spark linear combinations of the Q base outputs; the converse lets any Q−1 chosen rows vanish on a simple direction, then erases F remaining rows and splits at most 2E differing reports. This remains a distinct oracle from fixing the support or from demanding each row be decomposable.

## 3. A ten-slot improvement: combine the nested even-gap legs

For p simple in Λ^k(R^8⊕R²), write p=A+e∧B+f∧C+e∧f∧D. All graded contractions/projections are simple or zero, and their squared norms sum to ||p||². If A!=0 then D is a (k−2)-vector in the span of A: the projection of the input k-plane to R^8 is injective, and D is a double contraction of its image volume by the two extra coordinate functionals. Expand in an orthonormal basis of that projected k-plane. Each product E(A)^T E(D) reduces to a linear combination of two-generator words, hence is skew. Therefore T_k(A) and T_(k−2)(D) are orthogonal in the SAME half-spin space. If A=0 their orthogonality holds trivially. Their sum costs just eight outputs, preserving their total squared norm. B and C can be read separately with the eight-slot width profile.

This gives Q(3,10)<=8+7+7=22, Q(4,10)<=24, Q(5,10)<=24 and their Hodge duals; these are upper bounds, not exact tariffs. This is smaller than splitting every exterior summand as an independent norm register (30 for grade 3, 31 for grade 4, 32 for grade 5). The Stong lower bound is 16 in those cases, leaving a real gap. The mixed two-leg saving is possible because the retained pair arises from the SAME simple vector, not from arbitrary unrelated elements of the exterior powers.

A separate positive decomposable upper bound generalizes Shannon's Wronskian construction: a(t)=(1,t,...,t^(n−1)), read wedge of a and a+a^(j) for 1<=j<=k−1, all positive for t>0. The wedge equals a∧a'∧...∧a^(k−1). On a simple p it is the Wronskian of k independent row polynomials. Row reduction produces distinct leading degrees, so the leading Vandermonde coefficient is nonzero and the degree is at most k(n−k). Thus k(n−k)+1 distinct positive t suffice; no claim of exactness in general.

## 4. A physical bouquet realizing ANY linear top-grade Clifford read

Now regard odd k=2r+1 as the number of skew directions in the unitary Clifford family of real rank k+1. Gram is known, with a marked root U_0. Put V_i=U_0^*U_i and X_i=V_i−G_(0i) I. For a fixed linear read L of the k-vector p of skew coordinate minors, the operator
Z=i^(r+1) sum_I L_I (1/k!) sum_pi sgn(pi) X_(i_pi(1))...X_(i_pi(k))
is exactly C L(p), where C is the central Hermitian volume involution from the chirality note. This equality is Clifford multilinear alternation. Expand the centered words: at most k! 2^k unitary-word terms per nonzero coefficient. Coefficients are known from the Gram and L, even though V_i are unknown. Complex phases are allowed.

For each term z W, build a separate cycle through one shared marked root and h>=2 private vertices, with enough edges to compose W (pad with known identities). The private submatrix after tree gauge is the path block P_h with diagonal 3 and adjacent offdiagonal −1, tensored with I_D; it is positive definite. The inverse entry (P_h^−1)_(1,h)>0 by the Neumann series. Let the root edges have magnitudes t and 1, putting a scalar unit phase in the cycle product W. Schur elimination subtracts
    [t²(P_h^−1)_11+(P_h^−1)_hh] I_D
    + t(P_h^−1)_1h (e^(i theta) W+e^(−i theta) W^*).
Choose t,theta so the second term is a common positive scale times (z W+conj(z)W^*). The common scale can be chosen small so every t<=1; all private masses and the prefactor det(P_h)^D are known. Choose the root mass large enough for strict positivity. Sum over all terms. Since Z is Hermitian, the aggregate root block is exactly
    A I_D − lambda L(p) C
for known positive A,lambda (absorb the factor 2). The measured determinant divided by the product of private determinants is
    (A−lambda L(p))^(2^r a) (A+lambda L(p))^(2^r b).
For L(p)!=0 this is strictly monotone in the unknown integer a with a+b known. Thus ONE programmable bouquet determinant realizes one arbitrary linear exterior read, for any odd k and any multiplicity split. In particular the exact 16-output linear bank for k=5,n=9 is a physical rank-six Clifford orientation bank if repeatable named relative transports, scalar phase control and composed private cycles are available.

The graph carrier grows with the coefficient support: at most 1+h k!2^k times the number of nonzero exterior coefficients (with a common h>=max(2,k−1)); the scalar read count is not a graph-size or bit-complexity claim. Ordinary scalar theta mass variation still only reads Gram. The bouquet compiler gives the same distinction as Hadamard's SU(2) triangle case, but now uses the actual central multiplicity rather than assuming a scalar root before alternation.

## Three older mechanisms

* [D4 Paley triality fourth coefficient](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/research/gauss-projective-paley-d4-triality-fourth-coefficient.md): eight-site vector and two half-spin spectra are genuinely distinct, and a fourth exterior read removes the ambiguity. Here a single real half-spin module gives all middle-grade norm reads on eight slots.
* [October F1 signed flags](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/05-knowledge/results/session59_f1_geometry_and_information_20261025/signed-flags/BOARD.md): the Schubert flag grading should not be discarded under averaging; its exact mod-two box recurrence now provides a lower bound for the number of orientation coordinates.
* [Hodge degree-four exterior code](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/05-knowledge/results/hodge_degree_four_exterior_code_20261210.md): restricting to actual simple four-plane wedge lines, rather than all ambient tensors, is decisive. The present half-spin construction supplies a sharp real fourth-grade read but says nothing about the integral conic-product defect.

This is a local geometric/resource theorem, not a proof of the Hodge conjecture, degree-57 Moore existence, global shtuka, or arbitrary unitary inverse spectral theory.
