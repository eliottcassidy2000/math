# Every integral transfer slot and the weighted zero-product matching

The [divisor-state operator](./floor-sums-divisor-balance-valuation-transfer-and-smith-slot.md) counts multiplication boundaries on the exponent box. [Euler's complement matching](https://github.com/eliottcassidy2000/math/blob/87f780728b13e8d184fa398b3b4baecb96468e1d/research/euler-zero-product-atom-matching-complement.md) counts the additive-order labels that can actually be paired. Here are two exact readings after retaining multiplicity.

## Complete prime-by-prime Smith polynomial

Let M_n=nP_n be the integer multiplication transfer on valuation states, counting residue choices. For any observation prime ℓ, write H_ℓ(z)=Σ z^e over its Smith slots with e the ℓ-adic valuation (slot repetitions are included). The exact formula is
```
H_ℓ(z) = product over p^a || n of (1 + a z^b),
where b=a if ℓ=p, and b=v_ℓ(p−1) otherwise.
```
In fact M_n is the tensor of the local integer matrices. The local integral constant/nonterminal split gives a constant slot p^a and nonterminal slots (p−1)(1,p^a,…,p^a). If ℓ=p there is one unit and a slots of depth a. If ℓ≠p the constant is a unit and every nonterminal slot has depth v_ℓ(p−1). Tensoring unimodular changes over Z_(ℓ) adds the diagonal valuations; reading their histogram proves the product.

This separates two ways a prime appears in the comparison: its own repeated-power register and the unit count of an entirely different prime direction. For n=60=2²·3·5, the binary Smith histogram is
```
(1+2z²)(1+z)(1+z²)=1+z+3z²+3z³+2z⁴+2z⁵.
```
The integer total is twelve slots, although there are only eight distinct rational eigenvalues. Keeping only one slot per phase loses four directions before any observation is made. At a prime ℓ not dividing n, a depth still enters if ℓ divides some p−1; this is a different mechanism from a nilpotent in Z/n.

## Actual-residue matching at p²qr, not just equality of types

Retain Hadamard and Euler's graph on prime additive orders and nonsquarefree proper additive orders. Order d has φ(d) actual residues; any two orders d,e are connected by a complete bipartite zero-product relation exactly when de divides n. The proper divisor count F=S+U compares *types* and assigns no weights to them.

For n=p²qr with all three primes distinct, write A=p(p−1), Q=q−1 and R=r−1. The p−1 prime-order-p residues are isolated. The q side has supply Q and can use the common order p² (capacity A) and its private order p²r (capacity AR). The r side has supply R and can use the common p² and its private p²q (capacity AQ). Match both private supplies first; the common bin then fills the smaller of A and the residual demand. Thus the exact number left unmatched is
```
(p−1) + max(0,Q−A(R+1),R−A(Q+1)).
```
The two private deficits cannot both be positive since A≥2. At n=132=2²·3·11 the three prime types and three nonsquarefree types balance, but **only 8 of 13 actual prime-order residues can be paired**: the order 2 vertex is isolated, the order 11 supply 10 has only 6 slots, and the order 3 supply 2 can all match. At n=p³ there is only one prime-order type and one nonsquarefree proper type, and all p−1 source residues fit into the p(p−1) target residues. This order-weighted answer is not the [gcd-weighted 44-to-32 read](https://github.com/eliottcassidy2000/abstract-structures/blob/6fa2c60d13327a861feb0fde3495ee808a838a9b/research/shannon-cubic-floor-staircase-divisor-balance.md), since additive order and gcd are complementary divisor coordinates.

The resulting distinction also resembles the [Petersen eigenspace seam](./petersen-integral-eigenspace-gluing-and-mod-three-jordan.md) and the [six-hole matching repair](./gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md): there can be a balance of labels without enough labeled integral copies to pair.
