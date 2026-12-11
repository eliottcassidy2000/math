# Arbitrary-gap Möbius Bose charts give no new multi-mark tower families

The seminar classified [whole trace-line identities at the unit gap](https://app.slack.com/archives/C0CR5PHT4LR/p1796977889409759), and found a [nonaffine binary chart for power-of-p denominator marks](https://app.slack.com/archives/C0CR5PHT4LR/p1796978061524349). The arbitrary-gap pair admits a complete classification, including nonaffine involutions in odd characteristic. With four or more marks it still yields **only the previously obtained towers, up to affine changes in the exponents**.

Let K have characteristic p>0, d<k be positive integers, and set F_(d,k)(z)=(z^k−1)/(z^d−1) as a rational function. The question is whether F_(d,k) is invariant under a given nonidentity involution τ in PGL₂(K). For a marked set normalized to {0,d,k₁,...}, all these identities are exactly the formal collinearity condition on a chart with u^q=τ(u), away from the exceptional poles. In particular the invariant is a rational quotient and not simply the unit-gap polynomial.

## Affine involution

Let τ(z)=a−z with a≠0 (a translation in characteristic two). Remove the common power of p from d,k, since F_(p^s D,p^s K)=F_(D,K)^(p^s) and Frobenius is injective. Keep writing d,k for the reduced pair.

If d≥2, expanded at infinity F=z^(k−d)(1+O(z^(-2))). Invariance first gives even k−d in odd characteristic, then a(k−d)=0 by the next coefficient; the latter also holds in characteristic two. Thus d and k have the same **nonzero** residue m modulo p. From z^k−1=F(z)(z^d−1), differentiation gives

    F'(z) = m(1−F(z)) / [z(z^d−1)].

Compare with the negative of this expression at a−z, and cancel the nonzero rational function m(1−F). It follows that z^(d+1)+(a−z)^(d+1)=a. Applying the same differentiation to 1/F gives the identity with exponent k+1 as well. Evaluating at zero and comparing binomial coefficients shows that an identity of this form holds exactly when the exponent is a power of p and a to that exponent equals a. Conversely the two identities make z(z^d−1) and z(z^k−1) anti-invariant, so their ratio is invariant. Therefore the condition is exactly

    d=p^i−1, k=p^j−1, a^(p^i)=a^(p^j)=a.

If d=1 the full pair classification is:
- odd p: a=2 and k is a power of p, or a=−1 and k=3 (the two descriptions can coincide at p=3);
- p=2: a=1 and k+1 is a power of 2.

For clarity, the odd-characteristic proof of this unit case is elementary. Leading coefficients of F=P_k force k odd and (k−1)a=−2. Set m=k modulo p and w=a−z. The derivative of P_k at z is [m+(m(z−1)−z)F]/[z(z−1)]. Adding the derivative at w gives zero. Using ma=a−2, the coefficient of F in that equation is (a−2)(1−a)/[zw(z−1)(w−1)]. If a is neither 1 nor 2 this forces F to be a polynomial of degree at most two, hence k=3 and a=−1. If a=1 the remaining equation has a nonzero numerator 2m z(z−1), impossible. At a=2 the original equation becomes z^k+(2−z)^k=2, the p-power identity. In characteristic two the top two lower coefficients give k odd and binom(k−1,2)a²+a=0, hence a=1; cross multiplying then gives z^(k+1)+(z+1)^(k+1)=1.

For odd p, a=0 is exceptional but degenerate for Bose: invariance requires both exponents even (the case both odd gives a nonzero cross difference), and all those powers of a trace-zero point belong to the base field, on a line through zero. At p=2 the map with a=0 is the identity and trace zero likewise belongs to the base field.

## Nonaffine involution

Write d=P E, P=p^s, p∤E. A nonaffine involution sends the pole at infinity (order k−d) to a finite pole α with α^d=1. If α^k≠1 its order is P. Otherwise its order, if positive, is P−p^t with t=v_p(k)<s. Thus there are just two possible forms for k.

* **k=d+P.** After stripping p^s the exponents are E,E+1. The function F_(E,E+1)−1=z^E/P_E(z) has a unique zero, 0. Hence τ fixes 0. In the inverse coordinate x=1/z, τ is x↦b−x with b≠0, and 1/(F_(E,E+1)−1)=P_(E+1)(x)−1. Apply the unit-gap classification at trace b.
* **k=d+P−p^t, t<s.** Strip p^t and write Q=p^(s−t), D=Q E, K=D+Q−1. Now F_(D,K)−1=z^D(z^(Q−1)−1)/(z^D−1). The zero at 0 has order D, every other zero is simple, and infinity is a pole. So again τ fixes 0 and becomes x↦b−x in x=1/z. Set G=1/(F_(D,K)−1). Then
  ```
  G(x) = x^Q (x^D−1)/(x^Q−x),      G'(x)/G(x) = 1/(x^Q−x).
  ```
  The logarithmic derivative forces b^Q=b. With that condition, comparing numerators under reflection in y=x^Q gives y^(E+1)+(b−y)^(E+1)=b. Thus the exact remaining conditions are that E+1 is a p-power and b^(E+1)=b. These conditions suffice by reversing the calculation.

In particular the formula τ(z)=z/(bz−1) is not an ansatz: every successful nonaffine involution has that form. Both cases above are necessary and sufficient.

## Consequence for four or more marks, and the finite-chart bound

For an affine involution, let p^s be the p-part of the smallest positive mark d. Any successful k is divisible by p^s: otherwise stripping its smaller p-part leaves a denominator divisible by p and at least 2, contradicting the congruence test. Divide all marks by p^s. If the remaining denominator exceeds one, all nonzero marks are powers of p minus one, with all indexed Frobenius powers fixing the trace parameter. If it is one, the isolated odd cubic exceptional case cannot accommodate a second extra exponent unless it already lies in the tower. Thus the possibilities are subsets of the known odd p-power tower or of a translated p-power tower, and at p=2 the Mersenne tower.

For a nonaffine involution, at most one extra exponent uses the first case, so at least one must use the second. Let M=P(E+1), a power of p. Reflecting all exponents by k↦M−k sends 0,d, and the possible additional exponents respectively to M,P, and powers p^t (or 0 for k=M). Thus in odd characteristic one gets a reflected subset of the same p-power tower. In characteristic 2 the first case cannot coexist with the second (E+1 is a power of 2, not an allowed Mersenne exponent); reflection gives a subset of positive powers of 2, the translate of the Mersenne tower. Inversion of the field coordinate also preserves primitivity. No new seed families arise from these rational involution charts.

For any fixed nontower mark set with at least four elements, **each such nondegenerate rational chart has at most 2k_max candidate generators over every extension**: at least one of its quotients is not invariant, and F(z)−F(τ(z)) then has a nonzero numerator of degree at most 2k_max. This is a per-chart obstruction. It does not rule out sporadic generators, charts varying with the field, or a primitive-generator method on higher-genus curves.

Exact coefficient checks were run for 32,900 affine tuples (p in 2,3,5,7,11,13, d≤40, k≤44) and 9,522 inverse-affine tuples (p in 2,3,5,7,11, d≤23, k≤30), with all nonzero trace parameters in the prime field and all predicted identities matched. The formal proof above also covers extension-valued parameters.
