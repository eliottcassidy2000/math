# Mixed-weight Keller edges: simultaneous power-packet obstruction and finite positive-weight mate search

December 22, 2026. Extends the previous [mixed-weight first-lower-factor pole criterion](https://github.com/eliottcassidy2000/math/blob/02744fb898b7f849b6eea5654c87db21cdbc96ba/research/weil-planar-keller-mixed-weight-first-lower-factor-pole.md) to arbitrary globally exposed edge packets. The local edge and zero-block mechanism is the archived positive-weight [THM-2134](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/01-canon/theorems/THM-2134-preterminal-factor-edge-power-dichotomy.md); it is rederived for arbitrary signed weights. The new consequence is a simultaneous gcd/terminal invoice, an effective finite search when weights are positive, and explicit mixed-weight families where every first lower face contains every top factor and each of two decisive edges is itself a proper power. No claim of a general planar Jacobian proof.

## 1. Signed-weight factor-edge theorem

Work over C, set integral weights a,b, W=a+b, and assume a polynomial P has top weight md with m>=2, d>0 and top form R^m, R homogeneous of weight d with gcd of irreducible multiplicities one. Let F(z)=R^m+sum_(j>0) P_j z^j denote the weight-defect expansion (P_j weight md-j). If {P,Q}=1, after finitely many target shears Q->Q-c P^k the leading weight of Q must be nd with n>=1, m not dividing n. Indeed a leading bracket at weight zero would be divisible by R^(m-1) rather than a nonzero scalar; a bracket of lower weight cannot equal one. Above that terminal threshold the leading faces commute. For a homogeneous rational C of weight w commuting with R, Euler contraction of dR wedge dC=0 gives d R dC=w C dR; hence C^d/R^w is constant. Primitivity gives w divisible by d and C=c R^(w/d). The polynomial top face requires nonnegative exponent, and integer-power shears strictly decrease the top integer weight until the reduced exponent is not a multiple of m. None of this requires positive a,b.

Set D=(m+n)d-W>0 and expand the mate as G(z), {F,G}=z^D. Modulo z^D the full commuting train consists of the branches
    sum_(ell d<D) c_ell z^(ell d) R^(n-ell) (F/R^m)^((n-ell)/m), c_0!=0.
Here ell>=0 is an integer and negative branch exponents are allowed in the rational coefficient field. Induct on defect: subtract already chosen commuting branches; the next coefficient, below D, must commute with R^m and is forced by the rational homogeneous centralizer argument. The formal binomial branches commute with F because z is constant for the Poisson bracket.

For each irreducible pi|R define e=v_pi(R)>0 and
    tau=max_(j>0,P_j!=0) (me-v_pi(P_j))/j.
Use only nonradial edges tau*d>e. Let B be the gcd of all indices j attaining tau, A=tau B a positive integer, L=max(j at equality)/B. Set H(0)=1 and
    H(Y)=1+sum_(j=Bk at equality) res_pi(pi^(Ak) P_j/R^m) Y^k,
with coefficients in kappa=Frac(C[x,y]/(pi)). Let g be the gcd of all geometric root multiplicities of H. Equivalently H is a normalized g-th power, and no larger such divisor is possible. There is no need to take a root over an unspecified residue extension: H(0)=1 permits a normalized root over kappa whenever geometric multiplicities allow it.

For every n coming from a reduced mate, this edge forces
    m | n g  OR  (m+n)d-W <= B (floor(en/A)+L).              (1)
This is THM-2134's exact floor invoice, now for every integral weight with d>0.

Proof. Every term of F/R^m at defect j has valuation >=-tau*j. At defect Bk the leading branch has valuation >=en-Ak; its residual coefficient after dividing R^n and multiplying by pi^(Ak) is exactly [Y^k]H^(n/m). An off-edge choice has strict extra valuation. For any later branch shifted by ell*d the auxiliary valuation at a common defect is at least en-tau*defect+ell(tau*d-e), strictly higher. Therefore a nonzero edge coefficient at k with Ak>en and Bk<D would give a pole in the actual polynomial face of Q. All coefficients of H^(n/m) vanish on this full interval. If the second alternative in (1) is false, it contains L consecutive indices starting floor(en/A)+1. Writing H=sum h_iY^i and c_j=[Y^j]H^(n/m), the differential identity H C'=(n/m)H'C yields
    j c_j = sum_(i=1)^min(j,L) ((1+n/m)i-j) h_i c_(j-i).
L consecutive zeros propagate forever; hence H^(n/m) is a polynomial. Its multiplicity at every geometric root is integral, so m|ng. Conversely that condition makes the normalized fractional branch a polynomial. This proves (1). The zero-block argument and valuation separation are exact, not finite checks.

## 2. Coupled edges eliminate the terminal branch or give effective degree bounds

For each selected nonradial edge, the endpoint polynomial has nonnegative pi-valuation, so A L<=me. Consequently the terminal alternative in (1) implies
    (m+n)(tau*d-e)<=tau W.                              (2)
In particular if W<=0, terminal shortness is IMPOSSIBLE at EVERY nonradial edge, regardless of tail size, edge length, or whether the first lower face contains the factor. Select a nonempty set of nonradial edges with packet gcds g_i. Put g*=gcd(m,g_1,...,g_s). When W<=0, every reduced mate must have m/g* dividing n. If g*=1 then m|n, contradicting the shear reduction. Thus **collective power incompatibility is an unconditional first-coordinate exclusion at W<=0**. Individual edges may all be proper powers with g_i>1 and may each allow some nonmultiple exponent; only retaining the common n exposes the obstruction.

For arbitrary W, and a fixed residue r in {1,...,m-1}, at least one edge forbids the power alternative precisely when m does not divide r*g_i. For each such edge compute the exact terminal invoice
    J_i(n)=(m+n)d-B_i(floor(e_i n/A_i)+L_i).
Only n with J_i(n)<=W can survive. The floor is not approximated. Set
    U_i=lcm(m,A_i/gcd(A_i,e_i)).
Then J_i(n+U_i)-J_i(n)=U_i(d-B_i e_i/A_i)>0, an integer, and both the residue r and its power predicate are unchanged. Checking one interval 1..U_i and applying the positive arithmetic progression increments enumerates the finite candidate set for that edge and residue. Intersect these sets across the edges forbidding r and take their union across r. If the selected packet gcd is one every residue has at least one forbidding edge, so the reduced exponent n is drawn from a finite explicit list. An empty list excludes a mate at any signed weight. The upper threshold from (2) is an alternative simple bound; the floor-invoice enumeration is sharper. A genuinely radial edge is excluded from this test.

There is a practical new positive-weight consequence. If both a,b are strictly positive and the selected packet gcd is one, let n_max be the maximum surviving reduced exponent (or stop if empty). Any mate can be sheared so its weighted degree is <=d n_max. The finitely many monomials x^i y^j with ai+bj<=d n_max give a finite linear system in coefficients of Q, namely {P,Q}=1. Solvability is equivalent to existence of a polynomial mate for this P. We solve an explicit first-coordinate mate decision problem on this packet class, not automatic invertibility of every resulting map. In mixed weights a bounded top weight alone does not make a finite monomial set; the finite exponent test still applies but no finite linear search is claimed there.

## 3. Infinite explicit family with no missing first-lower factor

Let m have at least two distinct prime factors, choose g_1,...,g_s to be all distinct primes dividing m. Then each g_i>1, each g_i<=floor(m/2), and gcd(m,g_1,...,g_s)=1. Pick any p>=1 and distinct nonzero constants c_i. Set
    u=x^p y, pi_i=u-c_i, D0=prod_i pi_i, R=x D0.
For weights (1,-p), d=1,W=1-p<=0. The factors pi_i are irreducible (linear in y and primitive in C[x][y]), homogeneous of weight zero and pairwise distinct. The gcd of top-root factor multiplicities is 1.

For j=1,...,floor(m/2) choose a polynomial f_j(u) interpolating the independent values
    f_j(c_i)=binom(g_i,j) prod_(l!=i)(c_i-c_l)^(2j),
where binom(g_i,j)=0 if j>g_i. A polynomial of degree at most s-1 suffices by ordinary Lagrange interpolation; choose f_j=0 for j>max g_i. Define
    P=R^m+sum_(j=1)^floor(m/2) x^(m-j) D0^(m-2j) f_j(u)+Tail,
where Tail is arbitrary with weighted support <=m-floor(m/2)-1.

For every pi_i, e_i=1. Each displayed j-face has v_pi_i>=m-2j; it equals that value whenever f_j(c_i)!=0. Because j=1 is nonzero at every c_i, the exposed slope is exactly tau_i=2. Every arbitrary tail face has defect j>floor(m/2), so its slope <=m/j<2 and cannot alter the edge. B_i=1, A_i=2. In the residue field pi_i=0, x remains nonzero and
    res_i(pi_i^(2j) P_j/R^m)=x^(-j) binom(g_i,j).
Thus its normalized edge is H_i(Y)=(1+x^-1 Y)^(g_i) exactly, a genuine proper power of multiplicity g_i. No edge individually forbids all nonmultiple reduced exponents, but their combined gcd is one. The W<=0 theorem therefore excludes EVERY polynomial mate, including arbitrary low tails. The first lower face is x^(m-1)D0^(m-2)f_1(u); it contains x and every pi_i, unlike the earlier missing-factor family. The factor x itself has radial slope or smaller in the explicit truncation and is not used for the contradiction. No smoothness or automorphism claim is made for these examples.

The first 2-versus-3 microcosm is m=6, c_1=1,c_2=2, g=(2,3). With D0=(u-1)(u-2),
    P=R^6 + x^5 D0^4(u+1) + x^4 D0²(2u-1) + x³(u-1) + Tail,
    R=xD0, Tail weight<=2.
On pi_1 the edge is exactly (1+Y/x)^2, requiring 3|n; on pi_2 it is (1+Y/x)^3, requiring 2|n. Together 6|n, impossible after shear reduction. This is a concrete example of the same triangular versus paired 2/3 factor arithmetic the archive has often studied, but here the two certificates are logically independent and their common n is the enforced glue.

## 4. Exact replay and archive transfers

For all m=6,...,300 with at least two distinct prime factors, checked all nonzero reduced residues modulo m (35,008), 499 packet entries, 220 family templates. For each reduced residue there is a prime packet g_i with m not dividing n*g_i; its fractional power coefficient at k=floor(n/2)+1 is nonzero (exact integer product numerator) and preterminal. The finite floor period increment was independently checked 3,079,940 times over m<=18,d<=8,e<=5,A<=me,B<=8 with tau*d>e, using L=floor(me/A) as a worst-length control. These replays are consistency tests of the proofs above.

Fresh archive transfers:

* [THM2118 all-degree cubic Faber boundary-flux](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/01-canon/theorems/THM-2118-all-degree-cubic-faber-boundary-flux-coprimality.md) uses adjacent coefficients of a quadratic fractional power and a differential identity, rather than treating finite cancellation examples as a proof. Here the arbitrary edge polynomial's first-order recurrence gives an exact gap budget.
* [Square-sum Pythagorean elliptic interpolation](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/05-knowledge/results/square_sum_ppt_seed_elliptic_interpolation_20261019.md) obtains order dividing 10 and 12 from independent good reductions, then intersects the gcd to rule out torsion. Here every named local power packet restricts exactly the same n, and gcd gluing rules out an entire reduced exponent class without requiring common approximate roots.
* [S102 exact-period LRC packet atlas](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/05-knowledge/hypotheses/HYP-2886-lrc14-exact-period-packet-atlas.md) separates named arithmetic packets from their scalar counts or product capacities; the packet-safety multiplicativity defect is essential there. Our factor-edge restrictions are kept in separate residue classes until imposing one shared exponent. We do not import any open lonely-runner bound.
* The peer's [Raney repair growing-weight mod-three crossover](https://github.com/eliottcassidy2000/absolute-shtuka/commit/84ce4f02c684c2d9e3f8c12ef2a434a49b05e7c4) separates available coefficient layers from the true deficit residue. The exact floor period and the condition m|n g_i play related roles here, but this is an algebraic forbidden-pole argument rather than a positive path-count asymptotic.

The original THM-2134 factor theorem and THM-2136 Hermite compatibility remain load-bearing ancestry. We do not assert that every Keller leading form has a nonradial cohort with gcd one, that the remaining coarsened roots glue, or that this rules out central slopes. No general planar Jacobian, Fermat, Skolem or absolute-shtuka conjecture is proved.
