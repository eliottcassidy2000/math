# Planar Jacobian: collision factors over moving source lines

This extends the [fixed-pencil area and escape test](../planar_jacobian_collision_area_periods_20261202/README.md). The source-line parameter now moves in two directions, and taking a norm or trace replaces guesses about individual endpoint branches. These are exclusions for specified factor types, not a proof of the conjecture.

## 1. The area identity on the full line space

Let \(F=(P,Q)\) be a complex planar polynomial map of constant Jacobian \(\kappa\ne0\). Mark an ordered collision \(p\ne q\), \(F(p)=F(q)\), on the nonvertical line \(y=sx+b\). Set \(\delta=q_x-p_x\ne0\) and \(m=(q_x+p_x)/2\). On the collision relation the following one-form is exact:
\[
                  \delta\,db+\delta m\,ds.                 \tag{1}
\]
Indeed \(dS=P\,dQ+\kappa y\,dx\) for a polynomial \(S\). At a collision
\[
\frac{d(S(q)-S(p))}{\kappa}=q_y\,dq_x-p_y\,dp_x
=s\,d(m\delta)+b\,d\delta
=d[(sm+b)\delta]-\delta(db+m\,ds).
\]
This is not a first-order approximation. In a pencil of lines through a fixed point \((x_0,y_0)\), \(b=y_0-sx_0\) and the moving-direction exact form becomes \(\delta(m-x_0)\,ds\), half the difference of the squared horizontal distances from the center times \(ds\).

A fixed affine line has only finitely many ordered collisions by the polynomial immersion/normalization argument in the [previous note](../planar_jacobian_collision_area_periods_20261202/README.md). Off the diagonal, the full collision relation is étale over the first source point, since it is the base change of the étale map \(F\) and the off-diagonal part is open. Its irreducible components therefore have dimension two and project dominantly to the source. On the nonvertical chart, finite individual line fibres imply dominance over the two-dimensional line space \((s,b)\) for any nonempty such component. In particular the field extension down to \(K=\mathbb C(s,b,\delta)\) is finite. Taking normalized field trace gives an exact form **on the gap surface itself**:
\[
             \delta\,db+\delta\,\overline m\,ds,\qquad
             \overline m=\frac{\operatorname{Tr}(m)}{[\mathbb C(C):K]}.
\]
Thus the commuting derivations on the generic base must satisfy
\[
                 \partial_s\delta=\partial_b(\delta\overline m). \tag{2}
\]
The midpoint is now a testable trace, not a freely chosen branch label. One special case worth testing is an ansatz \(\partial_b\delta=0\): it requires \(\overline m\) to be affine in \(b\), with slope \((\partial_s\delta)/\delta\).

## 2. Three no-go statements for finite or constant gap factors

**No nonzero constant horizontal gap on a full collision component.** Suppose \(q_x-p_x=c\ne0\) identically on an off-diagonal component. Its projection to the first point contains a dense open set. Pick a target in the generic finite-fibre locus that avoids the image of the complement of that open set. Every point in the target fibre then has an outgoing collision along the component, with horizontal coordinate increased by \(c\). Iterating inside the finite fibre is impossible over characteristic zero. In particular the conclusion does not require the projected midpoint to be rational. The argument does **not** say a constant gap is impossible just on one individual parallel pencil.

**A globally finite component over the nonvertical affine line chart has ordered gap degree at least two; if its gap factor is invariant under sign, the degree is at least four.** Here finite means a finite morphism over all of \(\mathbb A^2_{s,b}\), not just finite fibres or finiteness after localization. The gap and its reciprocal are regular on the component and integral over the base. The constant coefficient of the monic minimal polynomial of \(\delta\) over \(\mathbb C(s,b)\) must therefore be a nonzero scalar: its norm and inverse norm are regular on the normal affine base. All coefficients are polynomial for the same integrality reason. Consequently a degree-one factor would give a nonzero constant; and a sign-invariant degree-two factor would be \(T^2+c\), which splits over \(\mathbb C\). This applies in particular to any finite dominating component fixed by endpoint exchange. If the generic line has exactly one unordered collision pair, the full ordered cover cannot be finite over the whole nonvertical chart: its generic two sheets either split into degree-one components or form one sign-invariant quadratic. Thus a unique-pair construction must have genuine finite-parameter escape somewhere.

**No globally finite family over an entire projective pencil of directions.** Fix a source point \(o\) and vary the lines through it. In a nonautomorphic Keller candidate each line has a collision by [Gwoździewicz](https://arxiv.org/abs/alg-geom/9305008), so some irreducible component of the resulting incidence curve dominates \(\mathbb P^1\). On its smooth projective normalization at least one of the four affine endpoint coordinates has a pole: otherwise all would be constant, and a fixed distinct pair determines a single line. In particular any dominating family has collision escape along some limiting line through \(o\). This does not assert that the common target images stay bounded. It distinguishes a projective pencil from restricting attention to a single affine direction chart.

## 3. Rational squared gaps: the surviving poles are constrained

Suppose on a dominating component of the full line chart \(\delta^2=f(s,b)\) is rational in the line parameters (for instance, there is only one unordered pair over a generic line). Fix a generic slope \(s\). Along this parallel pencil the coefficient of the highest horizontal power of at least one component of \(F(x,sx+b)\) is a nonzero constant in \(b\): it is the leading homogeneous part evaluated at \((1,s)\). The [vanishing-gap escape argument](../planar_jacobian_collision_area_periods_20261202/README.md) then rules out *every finite zero* of the reduced rational function \(f(s,b)\). To apply it even at a deleted base value, lift a place over such a zero to the projective normalization of the collision curve. If the endpoints stay finite they collide on the forbidden diagonal; if they diverge the constant leading coefficient forbids separation tending to zero. Hence, up to scaling \(\delta\) by a nonzero constant for this fixed slope, the only case to test is
\[
                         \delta^2=1/g(b),\qquad g\in\mathbb C[b].
\]

For nonconstant \(g\), write \(D=\deg g\), \(r\) for its number of distinct roots. The exactness of \(\delta\,db\) is equivalent to the existence of a polynomial \(a(b)\) with
\[
                 2g\,a'-g'a=2g,\qquad
                 \operatorname{rad}(g)\mid a,\qquad
                 \deg a\le \max(1,\lfloor D/2\rfloor).        \tag{3}
\]
To prove necessity, take the odd part of the primitive under \(\delta\mapsto-\delta\) in the nonsplit quadratic field; it is \(a\delta\). In the split rational case write the primitive directly as \(a\delta\). Then \(a'-a\,g'/(2g)=1\). A rational pole of order \(h>0\) at a root of multiplicity \(\mu\) cannot cancel, since its leading coefficient is multiplied by \(-h-\mu/2\); elsewhere a pole cannot cancel either. So \(a\) is polynomial, and comparison at each root forces its vanishing. At infinity a degree \(j>1\) can occur only if \(j=D/2\), to cancel the leading term. Conversely (3) differentiates to give the required primitive.

This gives a finite **linear system** in the coefficients of \(a\) for each specific eliminant. In particular:
 
- If \(r>\max(1,\lfloor D/2\rfloor)\) the gap is impossible. A squarefree denominator with at least two roots is always excluded. For \(r\ge2\), the total degree must be even and at least \(2r\).
- A root of multiplicity exactly two is impossible: \(\delta\,db\) has a simple pole on each of the two local unramified branches and nonzero residue.
- One pole of order \(\mu\ne2\) passes the differential test via \(a=(b-b_0)/(1-\mu/2)\). Multiple poles can pass too: \(g=(b^2-1)^3\), \(a=-b(b^2-1)\) satisfies (3). The latter control is an abstract gap with an exact primitive, not a Keller map.

**Independent Newton test at a finite gap pole.** If both components have positive horizontal degrees \(d,e\) with nonzero constant leading coefficients along a pencil, a colliding pair escaping over a finite \(b\) must have both horizontal coordinates with the same pole order. Equality of the outputs forces their leading ratio \(\rho\) to satisfy \(\rho^d=\rho^e=1\). It cannot be 1: the divided differences would then have nonzero leading term, just as in the vanishing-gap analysis. Thus finite poles in a rational squared-gap factor cannot occur at all when \(\gcd(d,e)=1\). More generally each candidate pole has to support a nontrivial common root of unity on top of passing (3). These are independent checks on a proposed factor.

The factor target has narrowed to the gap equations of higher field degree or genuine escape with restricted pole multiplicities and correlated midpoint motion. The replay checks the pole controls and denominator degree windows exactly, not numerical periods. No claim is made that an arbitrary prospective counterexample has a rational squared gap, or that the remaining repeated-pole cases produce a map.
