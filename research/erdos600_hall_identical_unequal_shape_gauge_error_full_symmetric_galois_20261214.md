# A fixed unequal Hall row shape can produce full symmetric Galois group

Fix any positive rational ordered shape (α,β) with α≠β and any n≥3. There are positive rational physical coefficients on an n-cycle, with **exactly this same prescribed shape on every row**, for which the optimal physical gauge error has Galois group S_n over Q. Clearing all physical coefficient denominators gives an integer instance without changing the field. For n≥5 the exact radius can therefore be nonsolvable by radicals. This is a statement about approximation by a chosen shape, not fixed-rational-matrix Hall leakage or the Erdős #600 gap.

The [ordinary equal-shape two-parent degree bound](https://github.com/eliottcassidy2000/math/blob/8dd94aab87756e0ac8dd08984b32750098c910e4/research/erdos600_hall_two_parent_gauge_degree_uncrossing_20261214.md) is n−1. The [first identical-shape example](https://github.com/eliottcassidy2000/math/blob/1f03798ec82e407ffa179b8f79fe0ca92a4cbf23/research/erdos600_hall_sharp_degree_equal_vs_identical_weighted_shapes_20261214.md) attains degree n using coefficients 1,2 and shape (1,2). The extension here preserves the entire symmetric group for *any* unequal ordered shape.

## 1. A repeated shape turns the optimum into a polynomial fiber

Reverse the orientation if necessary so R=α/β<1. Let A_i be the original outgoing physical coefficient at vertex i and B_i the incoming one, all with B_i≥A_i>0. If A′_i and B′_i are the proxy endpoint coefficients, gauge compatibility requires exactly ∏(A′_i/B′_i)=R^n. For 0≤ε<min A_i, the smallest available ratio at column i is (A_i−ε)/B_i: on the error diamond it is optimal to spend all budget decreasing the numerator when A_i≤B_i. Because the ratios range in intervals, the first feasible ε is the unique zero of
```
P(ε)−K=0,    P(t)=∏_i (A_i−t),    K=R^n ∏_i B_i
```
in (0,min A_i), provided 0<K<P(0). At that ε the outright minimum ratios close the cycle and give a strictly positive gauge and proxy. The proof uses no convex relaxation of the ratio constraint.

For a direct degree-only construction at every R<1, choose a sufficiently large prime P₀, put b=P₀−1, and use all physical coefficients b except one incoming P₀. Choose P₀ so R sqrt(P₀/b)<1. Then ε=b[1−R(P₀/b)^(1/n)], of degree n by the Eisenstein polynomial b X^n−P₀. For R=1/2 and P₀=2 this is the simple coefficient-{1,2} example (the stated inequality still holds).

## 2. Choose a degree-n cover with full monodromy

Take distinct positive rational A_i arbitrarily close to 1 so that the real polynomial P has distinct critical values. Such choices are dense among distinct real roots. Indeed P′ has n−1 simple real roots between successive A_i by Rolle, and each critical value is nonzero. If critical points c≠c′ have equal value, differentiating that equality with respect to any A_j moves the two values by different amounts: the derivatives are P(c)/(A_j−c) and P(c′)/(A_j−c′). The derivative through the moving critical point itself contributes zero. Thus each possible equality has empty interior, and a rational choice avoiding the finitely many equalities exists.

The complex polynomial covering P(t)=K now has n−1 distinct finite simple branch values. A small loop about each acts by a single transposition. These loops generate the monodromy, since a loop at infinity is their inverse product. The covering is connected, so this transposition group acts transitively and hence is S_n (the transpositions' edge graph on sheets is connected). Therefore the Galois group over Q(K) is S_n as well, since the geometric subgroup already is S_n.

## 3. Specialize within the physical interval

Choose the A_i so close to 1 that R^n(max_i A_i)^n < ∏_i A_i. Let B₁,…,B_(n−1) be rational values just above max_i A_i, and allow B_n to range over a small open interval also above that maximum. Throughout this interval K=R^n∏B_i is positive and below P(0). Moreover the allowed K form a nonempty real interval, and rational K there correspond exactly to rational B_n. By [Hilbert irreducibility with weak approximation](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=43), there are rational K in that interval with specialized Galois group S_n (exclude the finitely many proper subgroup resolvents). Each of the n roots then has the asserted full degree and splitting group; choose the unique one in the physical interval (0,min A_i).

This distinguishes three genuinely different statements: ordinary rows lose a deformation degree, unequal prescribed shapes need not lose any degree even when identical across rows, and the surviving polynomial need not be a radical such as a pure root. Compare the [coherence-versus-cost atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/coherence-vs-cost): the only global closure condition here is a product, but even that simple marked operation can carry the full permutation group.

## Explicit nonsolvable quintic on five parents

Take ordered shape (1,2), outgoing originals (10,11,12,13,14), and incoming originals all 14. The unique physical optimum ε∈(0,10) satisfies P(ε)=7⁵=16807. Translating X=ε−12 gives
```
F(X)=X⁵−5X³+4X+16807.
```
Modulo 2 it is X⁵+X³+1: no linear factor, and remainder X² modulo the only irreducible quadratic X²+X+1. A reducible degree-five polynomial must have a factor of degree at most two, so F is irreducible. Modulo 31 it factors as
```
(X²+5X+19)(X³+26X²+X+28).
```
Neither factor has a root in F_31 (check the 31 residues); both are irreducible and distinct. The Frobenius cycle type (2,3) gives a transposition after cubing. Since the Galois action is transitive of prime degree, the graph of conjugates of that transposition is connected (its equally sized components partition five points), so those transpositions generate S₅. This is a fully explicit nonsolvable quintic already with constant shape and one uniform incoming weight.
