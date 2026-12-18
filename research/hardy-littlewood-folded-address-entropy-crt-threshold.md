# The exact leading entropy budget of many folded prime addresses

The [three-mark deletion theorem](https://github.com/eliottcassidy2000/math/commit/90b8949b89b3b5d3de2dc0c848021a416a6b6198) leaves open what happens when **three or more conditioning addresses** already have CRT product comparable to X. The answer for information is exact to O(log log X): below X the addresses can still need independent digits, while above X their combined excess is shared information.

Fix any finite tested prime tuple and r distinct marked offsets outside it. On n in [X/2,X], mark first prime divisors, weight by their logarithms divided by log X per mark, and normalize prime-tuple weight by (log X)^t/X, with t the tested tuple size. Fold to the smaller of the prime radix and complementary divisor, retaining a fixed switch sector. Take the folded law P of any subevent of mass bounded below by a fixed positive constant. Each folded address a_i is of size O(sqrt X). Write L=log X, use natural-log entropy, and put P_r=product a_i (not the probability law). Then
```
sum_i H(a_i) − H(a_1,...,a_r)
  = E[(log P_r − L)_+] + O(log L).
```
In particular for a last mark b and row product A=product of all preceding folded addresses,
```
H(b | preceding addresses)
  = E[min(log b, (L−log A)_+)] + O(log L).
```
These formulas do not require the subevent to be determined by the addresses. They also hold with CRT least common multiples in place of products, up to a fixed error. No positive mass is asserted for any sector.

## Proof

**Harmonic reference and marginals.** Use the product reference Q=⊗Q_i from the [two-mark information comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/b81d4aa9139262b7b695e25d21d163f2760b106d): on an unswitched prime take weight G(a)log(a)/a, on a switched cofactor take G(a)/a. Here G(a) is the fixed-dimensional sieve multiplier over the larger primes dividing a; its normalizer is comparable to L in both cases. In the actual weighted measure, a single addressed progression has length ≫sqrt X. On it use the usual fixed-dimensional upper sieve for the t original forms and, if switched, one quotient form. The sum of all other marked log weights divided by L is bounded at every start, so the one-address marginal is ≪Q_i. Conditioning on the positive-mass subevent preserves that domination up to a fixed factor. Thus D(P_i||Q_i)=O(1) for every marginal. Also uniformly on its support −log Q_i(a)=log a+O(log L): the sieve factors have polynomial-in-L bounds, by summing reciprocal distinct prime divisors, and the possible extra factor log a contributes at most log L. In particular H(a_i)=E log a_i+O(log L).

**Pointwise joint upper bound.** At a nonempty folded address, gcd(a_i,a_j) divides the nonzero difference of the corresponding shifts. Thus the joint period q=lcm(a_i) is comparable to P_r by constants depending only on the shifts. There are at most X/q+1 integers in its CRT class in the interval. The prime radix at a switched site is determined by n and its address, so there is no extra multiplicity within the sector. Drop primality and bound all normalized mark weights by constants. For unnormalized joint mass w this gives
```
w(a)/Q(a) ≪ L^(t+r) (1 + P_r/X).
```
Taking logs and averaging yields D(P||Q)≤E[(log P_r−L)_+]+O(log L).

**Lower bound from the address support.** Split at P_r≥X, an event determined by the observed tuple. On this part, a joint law has support at most X·O(L^r), since each start offers at most O(L) prime divisors for any fixed shift. Its conditional entropy is at most L+O(log L). Its cross-entropy against Q is the conditional E log P_r+O(log L). On the other part use only nonnegativity of divergence. The binary split subtracts at most log 2 from the weighted sum of the two conditional divergences. Hence D(P||Q)≥E[(log P_r−L)_+]−O(log L).

Since D(P||Q) is total correlation plus the sum of the marginal divergences, this proves the first display. Apply the same argument to the preceding-address projection (all additional mark weights per n still sum to O(1)). Subtract the two total correlations to get the mutual information of b with the preceding addresses. Use H(b)=E log b+O(log L) and subtract that mutual information. The elementary positive-part identity gives the second display.

## Scope and an actual contrast

If a sector of mass bounded below satisfies A≥X and b≥X^δ for a fixed δ>0, the row collectively gives order log X information about b. For actual twins, the [pair-information theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/b81d4aa9139262b7b695e25d21d163f2760b106d) gives only O(1) information between any individual row coordinate and b. This still holds after the stated restriction by domination of the unconditioned pair law (the extra log-weight banks have bounded total per start), and the same product-reference log-density proof. Thus pairwise checks could miss a linear-size collective dependence. Existence of positive actual mass in that supercritical region is not proved here.

Under the illustrative independent uniform log-radix model, three folded row coordinates have uniform density on [0,1/2]; the probability their sum exceeds one is 1/6 by simplex volume. That model explains why eliminating the supercritical region by a two-coordinate seam argument cannot simply be assumed when a third row address is added. It gives no claim about actual prime density.
