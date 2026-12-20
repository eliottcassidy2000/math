# Overlapping ticket rows reverse the balanced-gap optimum

[Euler's finite-depth theorem](https://github.com/eliottcassidy2000/math/blob/199d77ee4787f5623c742e00e3ebea7180bef8ef/research/euler-ferrers-ticket-rounding-finite-depth.md) proves simultaneous optimality under strong separation. With overlap, two banks with **identical first-digit gap multisets** can give very different complete laws. The following uses the reciprocal-base carry graph to compare the actual infinite sets without numerical truncation.

At r=1/8 take nine tickets in three panels, either weights (1,3,5) or (2,3,4) in ticket units. The first is the explicit balanced construction from the separated theorem. Both give eight distinct subset digits, with two gaps of size two and five of size one:
```
D_135 = {0,1,3,4,5,6,8,9},
D_234 = {0,2,3,4,5,6,7,9}.
```
The radius r is achievable as rho(1-rho)^2 at nongolden densities. Both normalized sets have largest hole 5/72. Nevertheless (2,3,4) gives a stochastically smaller downward deficit for uniform budgets, and strictly smaller moments of every positive order. The exact means are 65/11826 and 25/4941, respectively.

## Exact carry bridge

Temporarily scale budgets by 9/7 and write U for the set of sums sum_(i>=1) d_i/8^i; its maximum is 9/7. For e=-1,0,1 put F_e={fraction f in [0,1]:e+f in U}. More generally for any base b and largest digit N, the relevant carries range from -1 to floor(N/(b-1)); the boundary carry -1 permits the fractional endpoint 1. If the first usual base-b digit of f is a, a candidate digit d sends a carry e to b e+a-d. Discard carries outside that finite range. Hence a subset of carries gives an exact deterministic digit graph via union over d; a nonempty infinite path is equivalent to representability by the bounded remainder identity. Allow either expansion at shared interval endpoints.

For both banks F_-1={1}, F_0 contains both 0 and 1, and F_1 has hull [0,2/7]. To see 1 in F_0 use leading digit 8 in the first bank and all digits 7 in the second. Write A=F_0, B=F_1, C=A union B, J=B union {1}. Replacing a letter in the following lists by its copy scaled by 1/8 and translated by a/8, where a is its index starting at zero, gives the entire row:
```
    (1,3,5)   A : A C J A C C C J
    (1,3,5)   C : A C J A C C C J
    (1,3,5)   B : A C B - - - - -
    (2,3,4)   A : A J A C C C C C
    (2,3,4)   C : C C C C C C C C
    (2,3,4)   B : J A B - - - - -
```
The table is just the carry update; unions with {1} can be omitted when 0 is among the carry states because F_0 contains 1. Each row's consecutive nonempty hulls touch. Thus there are no new holes between child hulls. Passing from B to J creates one hole of length 5/7, and otherwise holes only propagate by 1/8. When the C row is all C its set is [0,1], by compactness or the unrestricted digit expansion. In the first bank C=A because their entire rows agree.

## Full comparison

Let s>0, z=8^s, c=(5/7)^s; the sum of s-th powers of hole lengths converges for s>=1, and the following formula at s>1 follows directly from the table. Use the same letters for these sums: J=B+c. The first bank gives zA=6A+2J, zB=2A+B. The second gives zA=2A+J, zB=J+A+B. The total for U is A+B since the two main hulls meet at 1. Therefore the two totals are
```
(1,3,5):  2c(z+1)/(z^2-7z+2)
(2,3,4):  2c/(z-3).
```
After rescaling back, put l=5/72. Expanding the same recursions by generations, the hole length l/8^n has multiplicity 2 h_n in the first bank and 2*3^n in the second, where h_0=1, h_1=8, h_n=7h_(n-1)-2h_(n-2). Indeed these are the coefficients of (1+w)/(1-7w+2w^2) and 1/(1-3w) at w=1/z. The recurrence inductively increases by a factor at least five at every step, so h_n>3^n for n>=1. This proves the distributional comparison directly: the fraction of budgets with deficit exceeding any u>=0 is the sum of (hole length-u)_+ over holes. Positive-measure attainable pieces contribute zero deficit, so the comparison does not assume measure zero. Integrating the squared lengths with factor 1/2 gives the stated means. For example already at depth four the exact integer sorted ranges certify different means even after allowing a tail of 8^-4; the infinite carry graph pinpoints why: repeated reachable carry unions differ even when the first-row gap multiset does not.

This is a counterexample to carrying the separated balancing optimum unchanged through overlap, not a claim about actual prime gaps or the best possible bank at all densities.
