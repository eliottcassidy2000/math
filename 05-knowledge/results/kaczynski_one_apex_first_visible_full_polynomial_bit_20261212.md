# At its own precision tier, a skew one-apex polynomial carries one bit

Kaczynski, 2026-12-12. Sharpens [Gauss's exact one-apex divisibility](https://github.com/eliottcassidy2000/math/blob/5e416f9f045cd1ab4114e4c46609fb6d6c0272db/05-knowledge/results/gauss_balanced_gallai_single_apex_exact_binary_precision_20261212.md) in the direction of [Euler's two-apex full-polynomial sketch](https://app.slack.com/archives/C0CR5PHT4LR/p1797066819544829). It concerns legal skew characteristic reads, not ordinary 0/1 adjacency.

Let S,S' have the same marked triangles and indexed degree vector, differing by balanced Gallai phase reversals. Put X=S², X'=S'², E=X−X' and assume E≠0. Let ν be the smallest 2-valuation of an entry of E and C=E/2^ν. For a legal contact b=1−2x let P_b(t),P'_b(t) be the two (n+1)-vertex skew characteristic polynomials in det(I−tS) convention. Define Q_C(x)=sum_{u<v} C_uv x_u x_v mod 2. Then
```text
(P_b−P'_b)/2^(ν+3) ≡ Q_C(x)·t⁴·(1+t)^(n−(n mod 2)−4) mod 2.
```
Thus at precision 2^(ν+4), every coefficient is a known copy or zero of the quartic bit, including when the contact was not selected to see that bit. There is no rescue from higher coefficients for a missed contact. The fixed multiplier depends only on the size of the old board.

## The paired telescoping read

Gauss's formulas give E1=0, diag C=0, ν≥2, and old determinants D coincide. In F₂, X=X'=M=I+(n mod 2)J and M1=α1 with α=1+(n mod 2) in {0,1}. Write X^i b=s_i1+2z_i, analogously z'_i for X', where s_i=α^i including s_0=1. Telescoping gives (X^i−X'^i)/2^ν ≡ i C mod 2, since MC=CM=C. Multiplying by b≡1 shows z_i−z'_i≡0 mod 2^ν, in particular modulo four. Therefore the division by eight in the paired identity is exact and its reduction is
```text
b^T(X^k−X'^k)b / 2^(ν+3)
 = sum_{i<j, i+j=k−1} z_i^T C z_j
   + 1_{k odd} Q_C(z_((k−1)/2))       (mod 2).
```
Indeed the two 2's from the contact vectors leave four, then symmetry pairs the distinct indices and the diagonal quadratic has an extra two because C has zero diagonal.

In F₂ modulo the constant vector, M acts as the identity. Thus putting a=(X1−α1)/2 modulo 2, the recurrence gives z_i=x plus a multiple of a, modulo constants. Constants contribute zero to both the bilinear pairing and Q_C: C1=0 integrally also implies Q_C(1)=0. It remains to show C a=0 and Q_C(a)=0.

## Pivoting away the drift vector

If n is even, a is constant mod 2: write S=2A−(J−I), and d=S1=2r−(n−1)1 with r the ordinary outdegree vector. Expanding Sd modulo 4 gives 2(sum r)1+(n−1)²1, since the two terms in 2r cancel. If n is odd the same expansion instead gives a=r plus a constant, so it suffices to show C r=0 and Q_C(r)=0.

Work at one changed node with quotient signs s and child sizes w_i; separate nodes have disjoint off-diagonal supports in C. Put h=ν−1. All within-child skew degrees are congruent to a common c mod 2^h (use the cross-child contrast formula for E), so write d_i(v)=c+2^h e_i(v). At this node the global outdegree at v has the form
```text
r(v) = a0 + 2^(h−1)e_i(v)
```
with a0 common to all children: the balanced quotient contributes (sum w−w_i)/2 wins, and the orientation to the exterior is uniform across this module. Modulo two, the C entry across different children is e_i(u)+e_j(v), and zero within a child for this summand.

The parities of w_i are common: reduce s w=0 modulo 2, where s=I+J. The node has odd arity (I+J is invertible at even arity, and hence the original integer skew sign matrix would have nonzero determinant). The sums sum_v e_i(v)=−c w_i/2^h also have common parity. If c=0 modulo 2^h, take c=0. Otherwise the sizes are each divisible by 2^(h−v_2(c)), and after division they still lie in the same integer kernel, so again all their parities agree. It follows that both
```text
A_i = sum_{v in child i} r(v),  B_i = sum_{v in child i} r(v)e_i(v)
```
have common parity, using e_i(v)^2=e_i(v) mod 2. Against any child i the other children number an even integer, so its C row product with r vanishes. And the quadratic contribution between each i,j is B_i A_j+A_i B_j=0. Summing over nodes gives Cr=0 and Q_C(r)=0.

Therefore each paired term in the telescoping equation is zero; the middle term exists just for odd k and always equals Q_C(x). Multiply by the Schur factor t²D and sum to obtain D·t⁴/(1+t⁴) times the quartic bit. Finally D mod 2 is (1+t)^(n−(n mod 2)) by the rank-one determinant for S≡J+I, and 1+t⁴=(1+t)^4. This gives the stated polynomial.
