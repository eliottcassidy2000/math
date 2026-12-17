# Extend the uniform primitive Chowla quartet count by complementary squares

The [rectangle ensemble](https://github.com/eliottcassidy2000/math/blob/195a4e0dd98aa9e03e351c6a2d8af55ed1647224/research/twin-chowla-squarefree-four-cycle-uniform-rectangle-ensemble.md) counts all widths without duplication. Let q be the odd modulus, fix a named root with factors q0,q2, and put s=q0+q2, m=min(q0,q2). Its lower bound
```
 >>_(eps,eta) X / (q^(1+eps) s²)
```
for primitive squarefree-gated four-start quartets now holds as soon as
```
    q s³ <= X^(2/3-eta) m^(1/3)
```
for any fixed positive margin eta. If q is squarefree, a different argument gives the larger sufficient range
```
    q s³ <= X^(25/36-eta) m^(11/36).
```
For comparable shores these translate respectively to q<=X^(2/7-eps') and q<=X^(50/169-eps') with any fixed positive margin eps'. These are uniform bounds on arithmetic dependence witnesses, not on cancellation of their signs.

## Remove the fixed content before switching

Use the local filters in the [named-shore construction](https://github.com/eliottcassidy2000/abstract-structures/blob/c11f038e77cfc5ee745508e8f8d0f227160f9890/abstract-concepts/squarefree-dense-mobius-four-cycle-with-named-shores.md) at primes dividing the exact t-period L. On the j-interval after t=t0+Lj, of length T, each single quotient F(j)=A j+B has value size comparable to A T and range comparable to X/q_i, where A=L/(d q_i), d is its edge denominator, and q_i is q0 or q2. The lower bound T>>X/(q s³) follows from L<<q s⁴ as before. Set g=gcd(A,B) and F'=F/g, with step a=A/g and unit residue modulo a. The new size U is comparable to X/(q_i g), hence to a T and at most O(X/m). Any e coprime to L has e²|F if and only if e²|F'.

For Z<e<=U^(1/3), the unit progression gives O(T/Z+U^(1/3)) possible j summed over e. For e>U^(1/3) write F'=v e², with v<=O(U^(1/3)). Since F' is a unit modulo a, so are v and e. The congruence has O(2^omega(a)) unit classes for e modulo a, also for squareful a (the factor at 2 is bounded). Summing the resulting O(2^omega(a)(sqrt(U/v)/a+1)) estimates over v gives
```
 O_delta(X^delta (T/U^(1/3) + U^(1/3))).
```
Thus the tail in replacing an expansion by e<=Z is O_delta(X^delta(T/Z+U^(1/3))), including the fixed divisor-function envelope after multiplying eight expansions; at U^(1/3)<Z use just the stronger large-square estimate with e>Z. The rest of the rectangle-ensemble proof is unchanged. Take Z a sufficiently small fixed power of X, and delta still smaller. The new range makes T power larger than (X/m)^(1/3), so the main density dominates with margin.

## Squarefree moduli: use Nunes one quotient at a time

If q is squarefree then L, hence a, is squarefree by construction, since the four edge denominators were chosen squarefree. The [Nunes squarefree progression theorem, Theorem 1.1](https://arxiv.org/abs/1605.03347) applies in every reduced residue modulo a for a<=U^(25/36-delta). The second displayed range ensures this simultaneously for the eight forms: a<<q s³/(q_i g) and U is comparable to X/(q_i g). The harmless shift in the endpoint of the j-interval is handled by subtracting the two counts in F' at comparable positive heights.

Let H=c log X with a fixed sufficiently small c. At each quotient, subtract the full squarefree count for F' from the count passing just p<=H. This bounds the number of large-square failures at primes outside L by O(T/log X)+O(T U^(-delta'))+O(exp(O(H))). It is safe to count all large failures of F' here, even those at primes already controlled by the exceptional filters. For the *joint* main term retain every p|L filter exactly and all small-square filters at other primes by CRT. The boundary error is exp(O(H)) X^o(1). The joint local product is >> (log log X)^(-8): for p outside L there is a convergent positive product, and for p|L, p>=11, the loss is at most 8/p. Split the latter primes at (log X)^2, apply Mertens below it, and use L polynomial in X above it. The finitely many smaller primes have the positive fixed local bounds in the construction. Taking c small ensures the rounding errors are power smaller than T. So the union of the eight large-square failures cannot consume this joint density. Count all admissible widths as before; they remain uniquely recoverable from the minimum and maximum starts.

For balanced factors, s is comparable to q^(1/2) and m comparable to q^(1/2). The exponent inequalities are (5/2-1/6) log_X q < 2/3 and (5/2-11/72) log_X q < 25/36, which give 2/7 and 50/169. These must not be confused with the much wider ranges for a single pair of starts with four gates: a whole four-cycle has four edge denominators and a longer CRT period.
