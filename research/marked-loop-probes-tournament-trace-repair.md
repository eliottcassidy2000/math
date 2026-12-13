# Marked loop probes reduce hidden tournament traces to the unmarked subboard

This is a finite weighted-matrix probe, extending the [determinant-quotient kernel](https://github.com/eliottcassidy2000/math/commit/120688ed0ff75cf0f0ee5a43724f647eedefcf1d). The seed matrices can be tournament adjacencies, but a loop is a new measurement: it is not an arc flip or an unmarked tournament trace.

Let A and B have the same order n. On a specified labelled vertex set I, put an independent loop variable u_i at i. Suppose their resulting power traces agree modulo p^r as polynomials in the u_i, at every length. Write Q for the ratio of their ordinary normalized determinants det(I−zB)/det(I−zA). Then
```
Q = det(I−z B_without_I) / det(I−z A_without_I)  (mod p^r)
```
as formal series. The marked loop data do not automatically say the omitted subboards are the same. They say that the **entire determinant ambiguity lies on the omitted subboards**. Moreover those subboards have matching ordinary traces at the same precision.

## Why two loop coefficients suffice per variable

Work over the residue ring, initially treating all other loops as symbolic coefficients. Put P_A,P_B for the normalized determinants before adding the next loop u at vertex i. The rank-one determinant formula changes each determinant to P(1−u f), where f=z[(I−zA)^(-1)]_ii, so f=z+O(z²). The quotient after adding the loop is
```
Q [1 + u(f_A−f_B) + u² f_A(f_A−f_B) + O(u³)].
```
Matching traces means the z-logarithmic derivative of that quotient vanishes, equivalently its ordinary formal z-derivative vanishes (multiplication by z is injective and the quotient is a unit). From the constant, linear, and quadratic u terms we get Q'=0, (f_A−f_B)'=0, and f_A'(f_A−f_B)=0, respectively. Since f_A'=1+O(z), the last condition forces f_A=f_B, including in characteristic two. The diagonal resolvent is the principal-minor determinant divided by the full determinant. Equality of those ratios gives the stated quotient equality for deleting i. The remaining loop variables stay inside the two minors. Iterate to delete I; the derivative of the final quotient is zero, which also gives the unmarked trace match. The argument only needs powers up to two of **each** loop variable, with mixed terms retained; it is valid over the corresponding truncated polynomial ring at each deletion.

## Sharp consequences on tournaments

Let m_p(r) be the smallest order of two tournaments with equal ordinary traces mod p^r but different normalized determinants mod p. Marking max(0,n−m_p(r)+1) vertices guarantees the whole determinant mod p. If fewer are marked and n≥m_p(r), pad a sharp hidden-unit pair on the unmarked set by the same marked transitive block, with every cross-arc forward. The loops see only the common diagonal block, so they do not break the collision. Thus the threshold is exact and holds for any choice of the marked vertices. In particular the [ten-vertex solution at mod 8](https://github.com/eliottcassidy2000/math/commit/16c3db482095eba326f190293f038f718cf301b0) gives exactly n−9 loop marks, for n≥10, to guarantee the determinant **mod 2** at this trace precision. The modulus in this conclusion is not 8.

More generally, with n−|I| residual vertices and no multiple of p^a up to that residual order, equality forces the full determinants to agree mod p^max(r−a+1,0). This is just the quotient kernel for the two residual determinants, first seeking the least degree of a unit difference at the claimed modulus. In particular all n vertices marked guarantee the full determinant mod p^r. Knowing traces at a common loop on *every* vertex (a scalar shift A+uI) offers no such repair: its traces are binomial combinations of the unmarked traces and the known order.

## A finite weighted realization

A symbolic bank is not the same as evaluating arbitrary scalar loops at one setting. Nonetheless three values with pairwise unit differences suffice per variable: use a Cartesian grid, and compare the first 2n−1 traces at every setting. Clearing denominators in the logarithmic derivative gives a polynomial of degree at most two separately in each loop variable, and degree at most 2n−1 in z after multiplying by z. It must vanish on the grid, hence identically by unit-denominator interpolation. This works over Z/p^r for odd p using values 0,1,2, and over a dyadic unramified quadratic extension with three distinct residues. With only integer weights at 2, the same grid measured to precision 2^(r+|I|) also works: one-variable quadratic interpolation at 0,1,2 introduces at most one division by 2, so the full grid introduces at most |I| bits. These are sufficient probe costs, not optimal joint measurement counts.
