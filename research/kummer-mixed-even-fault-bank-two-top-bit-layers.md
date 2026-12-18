# Mixed even Kummer fault banks have two relevant binary layers

The [odd-tag law](https://github.com/eliottcassidy2000/math/blob/b44bf876a3dd9a084b0e639421be8c08fcb10383/research/riemann-kummer-mixed-order-fault-budget-odd-tags.md) gives exact local code requirements for mixed odd orders. For the **full jointly observable exponent group** at mixed even orders, odd tags still separate, but the binary code may use reports at *two* different 2-adic orders. The lower of those orders can save expensive top-order slots, even though it cannot touch the ordinary top binary digit.

## The order-two test

Fix the allowed order menu with lcm L and a specified multiset of physical report slots, each with its menu order. Define the target to be the quotient of the exponent group by the common kernel of **all** characters obtainable from the full menu, before choosing the slots' rows. Write D=2t+e+1 for t arbitrary wrong outputs and e flagged erasures, counted in physical report coordinates. Full recovery is equivalent to the chosen homomorphism having Hamming weight at least D on every nonzero target element. It is enough to test elements of prime order: any nonzero difference has a nonzero prime-order multiple, and multiplication cannot make a zero report nonzero. Necessity is immediate by testing such differences.

For every odd prime dividing L this gives the usual linear code of dimension equal to the support size, with nonzero coordinates possible only in slots at the highest power of that prime. Odd primary rows can be selected independently of each other and the binary rows by CRT, and the Kummer existence theorem then supplies one physical prime per chosen row. There is no assertion here about a target quotient that keeps just one marked exponent in the presence of nuisance variables.

## Which binary forms may a slot read?

Suppose L has 2-adic valuation a≥1. For each even order m write V_m for the binary space of supported quadratic classes with conductor dividing m. By the [mixed-order kernel theorem](https://github.com/eliottcassidy2000/math/blob/23bae6b34d01ea4afaec10ac89ea9a99c132ecdc/research/riemann-gilbreath-kummer-mixed-order-bank-repairs-quadratic-loss.md), let R be the intersection of V_m over all menu orders with valuation a. On the 2-primary side the observable group is
```
G = (Z/2^a)^k / 2^(a−1)R.
```
When a=1 the order-two space is just F₂^k/R; only odd/even alphabet distinction matters, and an even slot of order m reads a form from V_m^⊥ on that quotient.

When a≥2 the observable order-two space instead has a canonical exact sequence
```
0 → F₂^k/R → G[2] → R → 0.
```
The first map is multiplication by 2^(a−1) on a binary representative. The last sends x, represented in (Z/2^a)^k, to the binary vector determined by 2x=2^(a−1)r. Equivalently a representative of an element is 2^(a−2)r+2^(a−1)w. The exact sequence is one of binary vector spaces, but a splitting is not intrinsic and no carry-free identification via ordinary binary representatives is needed.

A slot of order m has the following restrictions to G[2]:

- If its valuation is ≤a−2, it is identically zero.
- At valuation a−1 it reads only the quotient R, by the restriction of a parity linear form in V_m^⊥.
- At valuation a it reads on the subspace F₂^k/R a form in V_m^⊥. **Every extension** of that form to G[2] is allowed: choose any lift of the prescribed row parity, then adding twice an arbitrary coefficient row changes its values on the quotient R by an arbitrary member of R^*. It leaves the values on the subspace unchanged.

The assertions follow by evaluating the displayed representative and noting that all outputs on G[2] lie in the order-two subgroup of the physical slot. Thus for a fixed multiset of orders the exact binary feasibility question is a finite linear-code design with these coordinate subspaces. Combine it with the odd-tag code conditions to get a necessary and sufficient fault test. This does not replace the constrained binary design with an unconstrained binary-code length.

## Five reports, but only three at the higher order

Take support {2,3} and menu {6,12}. In the top order the relation is sqrt(3)∈Q(ζ_12), while order six has no supported quadratic relation. Hence G≅Z/4×Z/2, and on its order-two space the order-six slots can read the second basis direction B but not the first direction A. Order 12 can read either independently. For distance three (one wrong report), at least three top slots are needed to see the pure A difference. At least five total slots are needed because three nonzero binary inputs each require weight at least three; every nonzero binary row contributes only two to their total weight.

Both limits are attained: use top rows A,A,A+B and lower rows B,B. For the odd tag 3, all five slots are eligible. Use the ternary forms (1,0),(0,1),(1,1),(1,2),(1,0), whose distance is at least three because a nonzero input annihilates at most one projective direction, and no direction occurs more than twice. CRT supplies the two lists simultaneously. The reported register is the observable quotient of this menu, not a recovery of the cyclotomically invisible bit.

These are distances of finite Kummer reports on the exponent register. They do not assert arithmetic primes in a specified height interval, or a result about the prime-2 leading wall.

The five rows also have an explicit prime realization. In each row z is a named primitive root of unity of the given order modulo Q; the reported pair is (z^t₂,z^t₃).
```
order   Q       z       t₂,t₃     reported pair
12      757     679      1,0         679,1
12      109     101      9,4          76,63
12      373     304      1,10        304,89
6         7       5      4,5           2,3
6       103      47      4,3          56,102
```
Trial division checks primality, and raising 2 and 3 to (Q−1)/order reproduces the two entries of each report. Testing z at order divided by two and by three certifies primitivity in all five rows.
