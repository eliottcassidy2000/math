# Third-order birthday geometry for every binary-power palette: limits 1−2/π and 12/π

Euler's Fano cubic computation (seminar 1798037878.960519) and the [all-power quadratic renewal theorem](https://github.com/eliottcassidy2000/math/commit/2727131b4ec2e2e15719dc303a9639e46dfaea94) extend to an explicit cubic formula at every q=2^d>=8. The affine line term not only persists: its large-palette coefficient has exact limit 12/π, while the ordinary skewness coefficient tends to 1−2/π. The two terms therefore have a definite asymptotic ratio, not a one-off Fano aberration.

Let m=q−1, increments on F2^d\{0} have probabilities 1/m+εx_a, sum x=0. Put S=sum x_a³ and L=sum over unordered affine additive lines {a,b,a+b} of x_a x_b x_(a+b). For fixed m, write renewal density
 ρ=1/μ+ε²K_m ||x||²+ε³(A_m S+B_m L)+O(ε⁴).
GL(d,2) acts transitively on each of the two distinct triple types (line or independent triple) and on repeated-index types, so these are all cubic invariants on the tangent plane. Below we compute A_m,B_m without enumerating any labeled color walks, by counting three-edge incidence shapes. The estimates give
 A_m -> 1−2/π,
 B_m -> 12/π.
These are large-m limits of the fixed-m Taylor coefficients; no simultaneous bias uniformity is claimed.

## 1. A universal three-edge moment table

A self-avoiding uniform path is a sequence of uniformly distinct field elements, with initial vertex fixed at zero (translation removes that restriction for increments). Its terminal returning edge may duplicate its last fresh edge. For an ordered triple of selected edges, denote by E its expected product of the three x-increments, conditional on the selected edge incidence shape. Let D_j=m(m−1)...(m−j+1). The pair (coefficient of S, coefficient of L) in E is exactly:

* three disjoint edges: (16/D_5, −48/D_5)
* adjacent pair + isolated edge: (−4/D_4, 12/D_4)
* 3-edge path: (1/D_3, −6/D_3)
* 3-edge star: (2/D_3, 0)
* triangle: (0, 6/D_2)
* duplicate edge and adjacent other edge: (−1/D_2,0)
* duplicate edge and disjoint other edge: (2/D_3,0)
* triple identical edge: (1/m,0).

Proof. GL(d,2) makes label tuples uniform within equality/line/independent orbits. If probabilities of all three equal, exactly two equal, distinct-collinear, distinct-independent are p_all,p_two,p_line,p_ind, the coefficients are
 p_all/m−p_two/D_2+2p_ind/[D_2(m−3)] 
 and 6p_line/D_2−6p_ind/[D_2(m−3)].
This uses sum over all ordered distinct triples = 2S by sum x=0; line triples contribute 6L. For edge pairs sharing one vertex, equal increments are impossible; disjoint pairs agree with probability 1/(m−2). Three distinct edge increments sum to zero iff the XOR of the vertices of odd edge-incidence degree is zero. For two odd vertices this is impossible, for four distinct vertices probability 1/(m−2), for six distinct vertices probability (m−7)/[(m−2)(m−4)]. The last follows by choosing five ordered distinct vertices: their xor coincides with one of the five iff the other four sum to zero, which has probability 1/(m−2) for each of the five disjoint possibilities; otherwise the required sixth occurs with probability 1/(m−4). Triangle has zero odd vertices so always collinear. All three equal on three distinct edges is possible only for disjoint edges, with probability 1/[(m−2)(m−4)] by choosing successive translated edge pairs. Hence p_two=sum pair-equality probabilities−3p_all and p_ind=1−p_all−p_two−p_line. Substitution gives the table. Duplicated edges reduce to the two-label identity, giving the last three rows. These computations require m>=7, as assumed.

The count of six-vertex zero sums is independent of the starting vertex being fixed: averaging all translations does not change any even-size xor or edge label.

## 2. Exact finite-sum cubic coefficients

Reuse the uniform quantities from the quadratic theorem:
 S_j=P(J>j), μ=sum S_j, ℓ the nonconstant eigenvalue of the uniform terminal-increment chain K_0, b the coefficient of the uniform-start terminal law derivative, c the coefficient of the conditional mean derivative. Write τ=b/(1−ℓ). Thus stationary distribution derivative is π1=τ x, mean interval derivative starting at a is c x_a. All of these are explicit scalar birthday sums from the prior note.

For each j>=0, enumerate abstract positions 0,...,j+1 (distinct colors), initial edge e_0={0,1}, j fresh edges e_u={u,u+1}, 1<=u<=j, and a possible repeat edge e_*={r,j+1}, 0<=r<=j. Every ordered uniform prefix with j fresh steps has probability total S_j, and conditional on that prefix each specified repeat destination r has probability 1/m. For a triple of edges let E(·) be the TWO-component moment-table vector above. Define four vectors

 U = m³ sum_j S_j sum_(1<=u<v<w<=j) E(e_u,e_v,e_w);
 V = m³ sum_j S_j sum_(1<=u<v<=j) E(e_0,e_u,e_v);
 W = m sum_j S_j sum_(r=0..j) [ sum_(1<=u<v<=j) E(e_u,e_v,e_*) + sum_(u=1..j) E(e_u,e_*,e_*) ];
 X = m sum_j S_j sum_(r=0..j) [ sum_(u=1..j) E(e_0,e_u,e_*) + E(e_0,e_*,e_*) ].

These are finite rational sums over indices only, with j=0,...,m−1. No color assignment enumeration. Then
 (A_m,B_m) = −[U+τ V+c(W+τ X)/(1−ℓ)]/μ².

Derivation. Expand the conditional mean m_a(p) and the terminal kernel K(p) as formal power series in ε, with coefficients (not factorial derivatives). The averaged third conditional-mean coefficient is U: every selected fresh edge contributes score m x, and the mean is sum of survivals. The contraction x·m^(2) is V: insert the initial edge score and multiply the uniform start average by m. For the stationary series, π^(2)(I−K_0)=π_0 K^(2)+π^(1) K^(1). Its contraction with the tangent x is (W+τ X)/(1−ℓ): W is the first term paired with terminal x, selecting two tilted edges among fresh AND terminal; X is x^T K^(1) x, selecting one tilted edge and retaining both the initial and terminal marks. The factor m (rather than m³) in W and X results from cancellation of the conditional repeat probability1/m with the two score/initial-sum factors. Thus the stationary third mean is U+τV+c(W+τX)/(1−ℓ). The first derivative of the mean vanishes, so reciprocation simply multiplies the cubic by −1/μ².

At m=7 the formula gives A=.22047508624077, B=1.46525684429488, in agreement with Euler/Euclid's rational Fano coefficients. At m=15: (.25094793980255,1.77502566268596); m=31: (.27960287353857,2.10353541337945). The computation is a finite incidence-shape sum instead of factorial-size stopped walks.

## 3. Exact asymptotic limits

Use μ~sqrt(πm/2), sum jS_j=m−μ, and sum j^k S_j=O(m^((k+1)/2)) for fixed k (Gaussian birthday domination). Also c=−μ+O(1), τ=1+O(m^(-1/2)), ℓ=O(1/m) from the prior theorem.

In U the number of selected fresh-edge triples of the three types path/pair-plus-isolated/disjoint is respectively (j−2)_+, 2 binom(j−2,2), binom(j−2,3), omitting invalid binomials. The path type gives leading (1,−6)m via m³/D_3→1 and sum (j−2)_+ S_j=m+O(μ). The next two types contribute O(sqrt m) and O(1), by the table denominators. Thus U=(m,−6m)+O(sqrt m) componentwise.

In V the initial edge is forced; the three counts are 1, 2(j−2), binom(j−2,2) for j>=2. Therefore V=O(sqrt m). 

In W the sole leading duplicate configuration is when the return immediately backtracks the last fresh edge, and the selected pair consists of that edge and the return. All three selected labels then coincide, giving moment (1/m,0); exactly one such configuration per j>=1 contributes sum_(j>=1)S_j=μ−1 to the ordinary component. All other terms total O(1). For repeated-edge cases with an adjacent different edge there are O(j) possibilities, moment O(m^-2); disjoint duplicates O(j²) with moment O(m^-3). For triples without duplicate edges there are at most O(j³) with forest moments O(m^-3); triangle cases (one per j) have O(m^-2) and no ordinary contribution. Multiply by m S_j and sum using the Gaussian moment bounds. Thus W=(μ,0)+O(1).

Finally X=O(1): at j=0 the initial and returning edge coincide and all three positions are identical, giving bounded ordinary contribution; at other j selected terminal duplicates adjacent/disjoint across the initial edge have O(1) or O(j) count with moments O(m^-2) or O(m^-3); nonduplicate selected triples have O(j²) count with O(m^-3) forest moments (one triangle contributes only O(m^-2)). The same summation bounds apply.

Therefore stationary cubic mean coefficients are
 (m−μ²,−6m)+O(sqrt m).
Divide by −μ² to obtain
 A_m→1−2/π, B_m→12/π.
Their combination A_m+B_m/6→1. The stationary contribution cancels a full μ² in the ordinary skew coefficient, but contributes only lower order to the line coefficient. Thus directional affine geometry and the common-state normalization have separate asymptotic mechanisms.

## Archive connections

- [Fano/Golay affine centroid support](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/golay-affine-centroids): the three-edge parity boundary tells whether distinct increments form a line, distinguishing four- and six-point affine sums.
- [Hidden mixed directions](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction): the cubic has a genuine missing line invariant even at equal ordinary third moment; this algebraic moment table supplies it without sampling the whole walk.
- [Shared-height register](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/shared-height): the uniform-start comparison and actual stationary renewal comparison differ by a full leading contribution, so both must be retained when passing to the π limit.

This proves a fixed-model cubic coefficient theorem for every binary-power palette. No claim about actual consecutive-prime statistics or global extremizers at arbitrary bias radius is made.
