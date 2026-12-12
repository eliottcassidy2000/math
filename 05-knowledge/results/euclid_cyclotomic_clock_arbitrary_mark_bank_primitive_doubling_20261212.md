# The minimum arbitrary-mark bank when doubling is primitive

This answers the arbitrary linear-combination question left by [the literal plateau bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797055963218339), using [the integral single-mark theorem](https://github.com/eliottcassidy2000/math/commit/5c25efbd97f5ca43f6679274ba04b08fe5f6b641). Assume p is odd and 2 is primitive modulo p². Let r be the cyclic clock depth, h≥1 its precision, H=min(r,h), and K the joint hidden branch module. A bank of vectors of K is faithful if any polynomial combination of the three operators p,F,D annihilating all bank vectors annihilates K. The minimum number of bank vectors, allowing arbitrary linear combinations, is
```
H       if H<r,
r−1     if H=r≥2,
1       if H=r=1.
```
So mixing cannot save a mark before reaching full precision, and it saves exactly one at full precision. The result need not hold when 2 has more than one primitive orbit or delayed wild order.

## Lower bound: many independent operators read the same line

Use e_s(b)=p^(h−s)x^b N_(r,s), with b modulo C_s=p^(r−s). The maximum doubling period is L_s=(p−1)p^(r−s−1) for s<r, and L_r=1. Let M=H for H<r and M=r−1 otherwise; for each 1≤s≤M define the alternating norm N_L(D)=∑_(i=0)^(L−1)(−1)^i D^i and
```
T_s(D)= N_(L_s)(D) − p N_(L_(s+1))(D)  if L_(s+1)>1,
        N_(L_s)(D)                     if L_(s+1)=1.
U_s   = p^(s−1) T_s(D).
```
In the first case the period ratio is p and the shorter period is even, so T_s reduces to zero modulo D^(L_(s+1))−1. In the second case the alternating norm has augmentation zero, so T_s is divisible by D−1. Thus U_s kills every deeper mark; it kills shallower marks by the power of p. At depth s the correction term is killed by p^s, and a nonprimitive displacement is also killed because its period divides L_(s+1).

For a primitive displacement, U_s sends e_s(b) to a nonzero element of the *same* one-dimensional line for all s. Indeed its coefficients in the group basis are p^(h−1) times the alternating character on the cyclic group of units, lifted from the clock modulo p^(r−s) to the full clock and extended by zero off the units. This character factors mod p, since its values alternate along powers of the primitive generator and the period mod p is even. Changing b multiplies it by its sign; the line is independent of its lift depth. The U_s are F_p-linearly independent as operators: on a primitive literal mark at depth s precisely U_s has nonzero value. But evaluating these M operators on k arbitrary vectors has image in k copies of one line. Consequently k≥M for a faithful bank. This argument counts arbitrary vectors, not only literal norms.

## Matching bank

If H<r, the H literal primitive marks already give the upper bound. If H=r≥2, keep the r−2 primitive marks at depths 1,...,r−2 and use a single mixed vector
```
e_r(0) + e_(r−1)(1)
```
for the last two. Both summands are fixed by D^(p−1), so decompose their generated module by the tame characters of this group (p−1 is a unit). At any nontrivial character the bottom summand disappears. On the trivial character the two terms are D-fixed. Write a putative relation there as a polynomial in p,F. Unless it belongs to (p,F)^r, its least degree d<r gives a nonzero leading ambient digit on e_r(0) at valuation h−r+d by the single-mark theorem. Its action on the projected e_(r−1)(1) is one digit deeper and cannot cancel it. Thus annihilating the mixed vector is equivalent to annihilating both original vectors. The combined bank is faithful. At r=1 the single nonzero bottom norm suffices and is necessary.

Direct residue-coset evaluation checked 342 literal inputs to the isolating operators across seven instances with p=3,5,11, matching the common sign line and every required zero. This is the finite integral operator-bank problem, not multiplication in the hidden ideal or an absolute comparison.
