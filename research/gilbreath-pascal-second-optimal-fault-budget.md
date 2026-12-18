# The first non-subcube optimal faults have an exact second threshold

The [first-budget rigidity](./gilbreath-pascal-sparse-cooling-threshold-rigidity.md) gives an optimal cooling gate only from a coordinate subcube at the first budget. Here is the complete next threshold in the same synthetic protected-prefix model. If a multilinear polynomial Q over F₂ has constant 1 and evaluation weight 2^(k−d), then either it is the product of d distinct (1+t_i), or it has **at least 3·2^(d−1) monomials**. At the latter equality, its form is exactly
```
 Q = [Π_(i∈S)(1+t_i)] (1+x+m),
 |S|=d−1,
```
where x is a singleton variable outside S and m is a nonempty monomial using none of S and not x. Thus the first non-subcube fault set at this rate has 3·2^(d−1)−1 flips, not just one more than the subcube. The statement is for d≥1; when d=k only the subcube is possible.

## Proof by slicing at the constant term

Base d=1: if Q=1+m_1+m_2 has half weight, the sum of the two monomial support sizes must exceed or equal half the cube. If both degrees are at least two, the positive overlap makes their XOR strictly smaller than half. Thus one is a singleton, and direct counting shows the other's variable set must omit it. The two-term lower case is the first-budget theorem.

For d≥2 induct across the number of variables. Write Q=A+tB. Throughout assume at most 3·2^(d−1) terms and use the [sparse weight bound and first-budget rigidity](./gilbreath-pascal-sparse-cooling-threshold-rigidity.md).

If B(0)=1, both A and B have weight at least the target unless one uses fewer than 2^(d−1) terms, which would force Q to exceed the target by the triangle inequality. When A has fewer than 2^d terms its weight is at least the target; the identity wt(Q)=wt(A)+wt(A+B) then forces A=B. The induction hypothesis classifies this half-size factor, giving a subcube or the displayed form. The only other possibility at the budget cap is A with exactly 2^d terms and B with exactly 2^(d−1). Then B is a rigid subcube factor P_S. Equality in wt(A)+wt(A+B)≥wt(B) requires supp(A)⊆supp(B). Hence A=P_S A' on the remaining coordinates: the function vanishes whenever a coordinate of S is one, and its restriction with all S zero supplies A'. Its term count forces A' to have exactly two monomials, 1+m, giving the desired form with x=t.

If B(0)=0, both A and A+B have constant 1, and each slice's weight is at least half the target by the sparse bound. A must attain that half. If B=0, simply remove the irrelevant coordinate. Otherwise A has strictly fewer than 3·2^(d−1) terms and induction gives A=P_D, the product on a d-coordinate set D. Its support is exactly the subcube D=0. Equal slice weights require wt(B)=2|supp(B)∩supp(A)|. The polynomial B has at most 2^(d−1) terms. Fixing all coordinates outside D yields a D-slice. On every slice where B has constant one it has weight at least two by the sparse bound, with equality only at 2^(d−1) terms and a (d−1)-coordinate subcube. Equality of the total weights therefore forces B to have exactly that many monomials, all surviving on each active slice, and to vanish on all others. At one active slice the D-projections of these terms must be distinct and form precisely the subsets of a fixed (d−1)-set S⊂D. Thus no cancellation is possible on any slice. All original terms must be active on the same outside-coordinate assignments, so their outside factors are the same monomial m'. Hence B=P_S m', and Q=P_S(1+x+t m') where x is the one member of D outside S. This has the displayed form. Conversely every displayed form has the exact count and weight, because its singleton x is independent of m.

## Exact protected-prefix count

For the original fault polynomial F=1+Q, let the h low binary coordinates be protected, so no nonconstant monomial supported entirely on them is allowed. All of S and x must be high, and m must use at least one remaining high coordinate (it may also use arbitrary low coordinates). Put p=k−h and r=p−d+1. The number of next-threshold fault sets is
```
 binom(p,d−1) · [ r(2^(r−1)−1) 2^h − binom(r,2) ].
```
The factor P_S is unique: its variables are exactly those at which setting the variable to one makes Q identically zero. For each x there are (2^(r−1)−1)2^h choices of m. When m is another singleton, the same pair was counted twice, so remove binom(r,2). Exhaustive coefficient-mask checks through k=4 agree, including 24 unconstrained witnesses at (k,d)=(4,2), and 9 for the same (k,d) with one protected low coordinate. This belongs to the exact synthetic gate model, not the actual Gilbreath prime wall.
