# Mixed character orders can repair the quadratic loss of a common Kummer order

The [single-order criterion](https://github.com/eliottcassidy2000/math/blob/40b68fe3e1d4e549ee330f7676da16f53a23e9ec/research/riemann-gilbreath-kummer-even-order-sign-readout.md) says a finite Kummer bank of one order M loses exactly the quadratic relations whose discriminants divide M. Using several *different* orders can restore a lost bit at their lcm. The correct repair involves only the orders with the largest two-adic valuation, not the lcm alone.

Fix support P and positive orders m_i (each can have its own finite auxiliary-prime bank). Write L=lcm_i m_i. For any even m let R_m be the binary subspace of supported square classes whose fundamental discriminants divide m; for odd m put R_m=0. At each order choose enough auxiliary primes to realize generators of its allowed character vectors, as permitted by the single-order Chebotarev argument. This gives the maximal information available from the chosen orders; no smaller bank is presumed complete.

If L is odd the full joint kernel on exponent vectors modulo L is zero. If L is even, put s=v_2(L), let J be the orders with v_2(m_i)=s, and set
```
G = gcd_(i in J) m_i.
```
Then the full joint kernel is exactly
```
(L/2) R_G  inside (Z/L)^k.
```
Thus the fraction of the leading signed shell signal visible in one *joint predicate* is 1−1/L if no relation in R_G contains the 3-coordinate, and 1−2/L otherwise. The statement about visible fraction presupposes the bulk and face equidistribution of the original signed-shell model.

## Kernel calculation

At order m the available characters are the annihilator of (m/2)R_m if m is even, and the whole dual if m is odd. Thus an exponent vector is invisible to a complete order-m bank iff its reduction modulo m lies in that relation subgroup. For each odd prime power dividing L, choose any order attaining its full valuation: the relation vector there has zero odd-primary component, forcing the exponent to vanish modulo that prime power. If L is even, an order attaining s also forces every exponent to vanish modulo 2^(s−1). Hence every joint kernel vector must have the form (L/2)b for a binary vector b. For an order with lower two-adic valuation this reduces to zero. For i in J it reduces to (m_i/2)b, because L/m_i is odd. The remaining conditions are b in every R_(m_i) for i in J. Divisibility of the quadratic discriminants gives their intersection exactly R_G.

The bulk coset index over the face subgroup is the order of the 3-coordinate class after quotienting by the other supported coordinates and the kernel. This is L unless the kernel projects nontrivially onto the 3-coordinate, in which case it is L/2. The one-bit predicate tests membership in the face coset in the joint image. Its probability is one on the aligned face and the reciprocal of the index on the bulk, giving the claimed readout.

## Two concrete repairs

* For support {2,3,5}, a single order-12 sensor can isolate only order six at 3. Instead use order four at auxiliary prime 1601 and order six at 1831. Their power characters kill 2 and 5 and have exact respective orders four and six at 3. A single predicate of the two outputs can therefore test the aligned 3-exponent modulo 12, retaining **11/12**, rather than 5/6. Here the highest two-adic valuation occurs only in order four, which has no supported relation involving 3.
* For support {3,7,11}, orders 42 and 66 both individually lose the isolated 3 parity: their quadratic relations are respectively {3,7} and {3,11}, with discriminants 21 and 33. They share their highest two-adic valuation, and their gcd is six, which has no such relation. The **complete joint banks** recover all exponent coordinates modulo 462. This second repair requires genuinely mixed character directions; joining only individually isolated 3 characters would still lose parity.

The joint predicate is one output bit once its inputs are acquired, not one physical prime read. These are fixed-order wheel-phase sensors and do not imply a prime-gap or absolute-shtuka descent theorem.
