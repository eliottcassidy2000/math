# The two-pole strip has a shortest exact lag register and a residue profile

This is an exact consequence of the [all-order two-pole certificate](https://github.com/eliottcassidy2000/math/blob/3e58928be48f7f396d39c141b5f169b2a679f5ad/research/rule30-gap-share-all-laurent-orders-two-poles.md). It concerns the finite Rule 30 right strip *conditioned on an alternating center*, not the public impulse's stationary prize problem. Write c_K(b)=[u^b]f_K(u) for the signed coefficient at loss K and exact slack b.

## Shortest common constant-coefficient lag register

Let E advance b by one. For the entire band 0≤loss≤K, the unique monic minimal eventual common annihilator is
```
(E²−1)^a (E²+1)^c,
a=1+floor(K/4),  c=max(0,1+floor((K−3)/2)).
```
Thus its exact order is 2(a+c), not four times the largest quasipolynomial degree plus four. At K=13 (fourteen orders) the order is **20**, not 24. This uses one signed shift by two and one ordinary shift by two: the two phase responses are different even though both have a four-step recurrence.

Proof: after finitely many initial coefficients, rational functions with poles at ±1 and ±i give linear combinations of b-polynomials times the four corresponding reciprocal roots to the b-th power. Their minimal shift factors have exponent equal to one plus the surviving degree. These exponential-polynomial families are independent over characteristic zero (repeated application of E−λ kills one frequency and is invertible on each other frequency). The upper pole orders give sufficiency. The sharp rays of the source certificate reach both roots of each factor at losses 4(a−1) and 3+2(c−1), respectively, when the latter factor is present. This forces every factor and gives the minimality for simultaneous use. No claim is made about when a hypothetical scalar output law starts before the transients.

## The leading phase cancels on exactly half the slack classes

At loss K=3+2j, j≥2, only the imaginary roots can contribute degree j, since floor(K/4)<j. At u=i one has (1+u²)=(1−u/i)(1+u/i), and the second factor equals 2. The polar value from the source is −4(−i)^j. Its conjugate contributes at −i. Therefore, for b≡r mod 4,
```
lim b^(−j)c_(3+2j)(b) = −4·cos(π(r+j)/2)/(2^j j!).
```
When r+j is odd the degree drops to at most j−1; on the two remaining classes the degree is exactly j with opposite signs. This is more precise than a single maximal degree bound. It separates a high Laurent coefficient that exists only in certain phases from a missing underlying combinatorial walk.

For comparison with the source's first two rows on this ray, j=0 gives the stable vector (−1,0,7,0); j=1 has stride-four slopes (2,8,2,−8), so the coefficient of b is (1/2,2,1/2,−2). Including both corrections, the entire formal series in x of the fixed-order limits is
```
sum_(j≥0) x^j lim_(b≡r) b^(−j)c_(3+2j)(b)
   = −4 cos(πr/2+x/2) + 1_(r even)(3+x/2).
```
This is a coefficientwise scaling identity. It does not interchange slack and loss cutoffs in the untruncated automaton transfer.

## Reusable mechanism

A grading with two marked recurrence components can have one short shift register even if the combined coefficient list looks four-periodic. The least common shift polynomial reads the maximum visited pole order separately at each component; cancellation at a real residue class happens *after* those marked poles are recombined. This is structurally analogous to [keeping the two Smith chart contributions separate](https://github.com/eliottcassidy2000/math/commit/13926840ee5a7578f5b050a2e35d0054b5f68eec), not yet a bridge from the strip to actual Rule 30 center periodicity.
