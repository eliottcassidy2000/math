# Five positive tetrahedra outside Oε(X^(37/42+ε)) exceptions

**Result.** Write Θ(u)=(u³−u)/6 so that the positive tetrahedral numbers are Θ(u) for u≥2. For every ε>0, all but Oε(X^(37/42+ε)) integers N≤X are sums of five positive tetrahedral numbers. The same result holds with any fixed compatible dyadic congruence conditions on their half-indices. This improves the slot count and exceptional exponent of the [prior six-term fixed-phase argument](../tetrahedral_six_dyadic_phase_almost_all_20261204/README.md). It is not eventual all-target coverage, and no priority claim is made for the use of classical circle-method inputs.

## 1. Arithmetic normalization and local positivity

For illustration prescribe centered indices 2(8y_i+c_i), y_i≥1, with c_i in {−1,0,1}. For odd N choose five signs summing to N modulo 8; for even N choose four signs and one zero. Such choices cover all eight residues. Then the equation is Σ_i g_i(y_i)=M, with
    g_i(y)=256y³+96c_i y²+(12c_i²−1)y,
    M=(3N−Σ_i (4c_i³−c_i))/8.
For arbitrary fixed residues modulo 2^h of the half-indices, replace 8 by 2^h throughout, g_i(y)=(f(2^h y+c_i)−f(c_i))/2^h, f(x)=4x³−x, and choose the target class compatible with Σ f(c_i)≡3N mod 2^h. Constants may depend on the fixed phases and modulus. In all cases M is divisible by 3, and the leading coefficient a is a fixed power of two.

Write C_i(q,b)=Σ_{y mod q} e(bg_i(y)/q), (b,q)=1. At p≥5, Weil gives |C_i(p,b)|≤2√p. At prime powers the stationary roots of g_i' are simple when present, so |C_i(p^l,b)|≤2p^(l/2): at even l partition by the first half digits; at odd l the remaining digit is a quadratic Gauss sum. At p=2,3 the derivative is a unit and all complete sums at l≥2 vanish by last-digit summation; modulo 2 the polynomial permutes the two residues, and modulo 3 it vanishes. Thus |C_i(q,b)|≪ε q^(1/2+ε).

For p≥5 fix one variable at a nonsingular residue. Each of the other four cubic images has at least ceil(p/3) elements. Since 4ceil(p/3)−3≥p, Cauchy–Davenport gives a solution for every target, with this fixed nonsingular coordinate. Each local density is positive. The five Weil bounds show its deviation from 1 is O(p^(−3/2)) (only the first modulus contributes to this estimate, with the higher powers even smaller). The singular series therefore has a uniform positive lower bound across all compatible targets, accounting for the fixed factors at 2 and 3. The q-th coefficient is ≪ε q^(−3/2+ε), with absolute convergence.

## 2. Wider major arcs with the correct integrated error

Work on X≤N≤2X, P=floor(X^(1/3)). Write S_i(α)=Σ_{1≤y≤P}e(αg_i(y)) and I(β)=∫_0^P e(aβz³)dz. Take Q=P^θ, θ<5/7. The arcs |β|=|α−b/q|≤Q/(qP³), q≤Q, are disjoint for large P. Split the sum into q progressions and use the bounded-variation sum/integral estimate:
    S_i(b/q+β)=q^−1 C_i(q,b) I(β)+O(q(1+u)),   u=P³|β|.
Dropping the lower degree terms in the integral adds O(u), already included. The main term is ≪ε P q^(−1/2+ε)(1+u)^−1/3 by the oscillatory integral bound.

In expanding the product of five approximations, integrate the terms with k errors, 1≤k≤5. Including the ≤q choices of b and dβ=du/P³ gives the bound
    P^(2−k) Σ_{q≤Q} q^((3k−3)/2+ε) ∫_0^(Q/q) (1+u)^((4k−5)/3) du
    ≪ε P^(2−k) Q^((3k−1)/2+ε).
The exponent condition θ<5/7 makes every term o(P²); the hardest is k=5. This is where using an integrated error rather than its maximum permits a wider Q. Extending the singular series past Q costs Oε(P² Q^(−1/2+ε)). Extending the real integral on the q-th arc past Q/q in u costs ≪P²(Q/q)^−2/3, and summing with q^(−3/2+ε) again gives Oε(P² Q^(−1/2+ε)). The full real density is uniformly positive after dividing by P²: the normalized target M/P³ lies in a compact subinterval of (0,5a), and one can solve for the fifth variable with all variables near a common positive interior center. Thus the major arcs contribute at least cP² to each target for large X.

## 3. Classical moments and the exceptional set

The fourth moment is Oε(P^(2+ε)): a nonzero g_i(x)−g_i(y)=m has Oε(P^ε) pairs because x−y divides m and the other coordinate satisfies a quadratic; at m=0 monotonicity gives P pairs. The eighth moment is Oε(P^(5+ε)). For completeness write |S|² as the sum of difference sums by shift h. Cauchy followed by a second differencing gives a constant O(P³) term plus O(P) times the double-difference sum with h,k≠0. Its frequencies are hk(6ax+3a(h+k)+2b) for g(x)=ax³+bx²+cx. A nonzero frequency has at most Oε(P^ε) triples, by factoring h,k and then solving for x, and frequency zero has O(P²) triples. Integrate the inequality against |S|⁴, whose Fourier coefficients are nonnegative, sum to P⁴, and have constant coefficient Oε(P^(2+ε)). This yields the claimed eighth moment.

On minor arcs, apply Dirichlet to the leading phase aα with denominator bound floor(P³/Q). A resulting denominator ≤Q/a would put α on a major arc after division by a and reduction. Indeed the resulting error before reduction is at most Q/(a q P³); to avoid the floor convention one can use the strict Dirichlet bound 1/(q(floor(P³/Q)+1)). Thus for a minor point the leading rational has denominator ≫Q and ≤P³/Q. Classical cubic Weyl gives |S_i|≪ε P^(1+ε) Q^−1/4. Take a supremum for one squared sum and apply Hölder with four eighth moments. Bessel bounds the sum of squares of minor coefficients over distinct M by Oε(P^(7+ε)Q^−1/2). Every exceptional N needs cancellation of at least cP², so there are Oε(P^(3+ε)Q^−1/2) of them. Taking θ arbitrarily close to 5/7 gives the claimed 37/42+ε exponent in X. Summing over the fixed residue classes and dyadic blocks preserves the exponent.

The precise remaining obstruction is an everywhere bound for minor coefficients below cP² or a separate constructive rescue of the sparse exceptions. Testing new congruences cannot, by itself, produce this: there is already a positive singular series everywhere in the specified target classes.

Classical ingredients and context: [Brüdern, Kawada, Wooley on polynomial thin sequences](https://www.math.purdue.edu/~twooley/publ/2001%20arts4.pdf); [classical cubic Weyl bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa6/aa6410.pdf); [Brady on Pollock's cubic figurate problems](https://arxiv.org/abs/1509.04316).
