# Optimal cyclotomic mark packing through the tame and bottom levels

This extends the [fully wild arbitrary-bank theorem](https://github.com/eliottcassidy2000/math/commit/b9708053533c4f84e5a6ea0c92c02991bb1f8356) through the tame and bottom levels when the order does not have a delayed wild plateau. It also extends the [single primitive orbit calculation](https://github.com/eliottcassidy2000/math/commit/1bc630cb42a80fc46d748e090ecb88c448cbeec6).

Let p be odd, o=ord_p(2), and assume v_p(2^o−1)=1. Put c=(p−1)/o, the number of unit doubling orbits modulo p. In the depth-r integral hidden clock at precision h, put H=min(r,h). A bank of arbitrary hidden vectors detects all polynomial combinations of p,F,D, modulo their common annihilator, with the following optimal number of vectors:
```
ceil(H/c)       for H<r,
ceil((r−1)/c)   for H=r≥2,
1              for H=r=1.
```
At full precision the bottom mark costs no additional vector beyond the packed nonbottom bank. The case of delayed wild growth at the end of the bank is not covered.

## The lower bound persists at the tame drop

The maximal primitive-mark period at depth s<r is L_s=o p^(r−s−1), and L_r=1. Here o>1 since 2−1=1. Fix a nontrivial tame character λ, lifted to an o-th root of unity in Z_p. Use the weighted norm N_(L,λ)(D)=∑_(i=0)^(L−1) λ^(−i)D^i. For s through H if H<r, or s through r−1 if H=r, define U_s=p^(s−1)T_s(D), with
```
T_s = N_(L_s,λ) − p N_(L_(s+1),λ)    if L_(s+1)>1;
T_s = N_(L_s,λ)                       if L_(s+1)=1.
```
In each case T_s is divisible by D^(L_(s+1))−1: in a wild step the remainder is p times the shorter norm, and in a tame step the augmentation of the weighted norm is zero. Therefore U_s kills all deeper marks and all nonprimitive marks of depth s; the factor p^(s−1) kills the shallower ones. On a primitive literal mark of depth s it is nonzero, and its group coefficients at ambient valuation h−1 give the λ-eigenline on its unit doubling orbit lifted from residues mod p. Lifting does not change the eigenline because the character is tame and each mod-p orbit lifts transitively to its own orbit modulo every higher power in the no-delay case. Every U_s sends every vector into the same c-dimensional space, while the U_s are linearly independent over F_p by their isolated depth tests. Thus k arbitrary vectors require ck at least the stated number of depths. For r=1 the module is nonzero and the sole bottom mark is faithful.

## Packing and absorbing the bottom norm

For each of the c doubling orbits Ω mod p, define an ambient support channel: group exponents u≠0 whose reduced unit u/p^(v_p u) lies in Ω. Every mixed word applied to a primitive mark e_s(b), s<r, stays in that mark's channel: D rotates the unit, F raises valuation while retaining the reduced unit, and p partitions or multiplies coset indicators without altering their support channel. More explicitly the nonzero terms of p^i F^j D^k e_s(b) have valuation j, with j<s and reduced unit in the same orbit. Hence a sum with one such mark per channel has the intersection annihilator. Pack groups of c primitive marks as usual.

If H=r≥2, choose the last group to contain the tame mark e_(r−1)(b) and add e_r(0) to that sum. The lower-bound bank size counts only the r−1 nonbottom depths. On every nontrivial tame component the bottom vanishes, so support channels still separate all reads. On the trivial component, both the bottom and projected tame mark are D-fixed. Let f=P(p,F,1) be the specialization of a putative annihilating operator. If f is nonzero modulo (p,F)^r, its least total degree d<r produces, on the bottom, a nonzero leading digit at ambient valuation h−r+d. That digit is a linear combination of nested indicators of divisibility by p^j for 0≤j≤d. Restricting it to the tame mark's channel **together with exponent zero** is injective: that channel meets every nonzero valuation stratum and exponent zero reads the last constant. The tame mark's own f output starts one ambient digit later, and all other marks in the packed vector stay in their separate channels and avoid exponent zero. Hence no cancellation is possible. So f kills the bottom and its trivial tame companion; ordinary disjoint-channel extraction then kills all the remaining components. This proves that the mixed sum has exactly the joint annihilator of its original marks.

The case c=1 includes 2 primitive mod p² and is the previous common-line theorem. The proof also explains why an arbitrary shallow mark is not a safe partner for the bottom: the argument uses that the chosen partner has no wild variation on its trivial tame component. These are finite integral clock-operator tests, not a statement about products of hidden ring elements.
