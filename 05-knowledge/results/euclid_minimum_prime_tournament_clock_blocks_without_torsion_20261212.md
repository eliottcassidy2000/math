# The smallest prime tournament clocks without the torsion constraint

Dropping the Smith torsion-order match from the [four-read local optimization](https://github.com/eliottcassidy2000/math/commit/85074bf593c128ed2549bf426ba56c779be54c58) gives a different sharp answer. Require two distinct p-power cycle inventories, p an odd prime, to match their total sites, number of cycles, and number of invariant labeled tournaments. Let r run from 1 to (p+1)/2, and let t(r) be the least odd integer at least
```
max(r+2, 1+ceil((p+1)/r)).
```
The minimum per side is
```
min_r (p^3 + p^2(r+1)t(r) + pr)/2.
```
The minimizing pair is unique up to exchange, and the answer is p³+O(p^(5/2)). At p=3,5,7,11 the sizes are 60,240,546,1892, versus 60,240,616,2112 when additionally matching torsion orders. At 7 the extremizers have multiplicities (14,6,10,0) and (0,29,0,1) at lengths 1,7,49,343. If each clock must have no fixed points, multiply the optimum by p and shift all lengths by one p-adic level.

## Reduction to a two-variable lattice

The four-read upper bound N₀=p(3p+1)(p+1)/2 is less than p⁴. Thus a minimum uses only lengths 1,p,p²,p³. Write the difference of the cycle inventory polynomials as
```
D(X)=(X−1)(X−p)(aX+b)
```
using the matched cycle and site counts. Choose the sign so a≥0. With K(i,j)=p^min(i,j), direct multiplication gives KD=p(p−1)(0,−b,−ap,0). If S is the sum inventory, the invariant tournament condition is SᵀKD=0. When a=0, equality is impossible for a nonzero D because S₁>0 and b≠0. For a>0 it forces b<0: if b>0, both terms cannot vanish, since D₁ and D₂ cannot both vanish; if b=0, D₂≠0. Set r=−b>0.

The positive side of D already has mass a(p³+p²)+p(p+1)r. It exceeds N₀ if a≥2, and for a=1 gives r≤(p+1)/2. Now the equality is r S₁=p S₂. Since gcd(r,p)=1, write S₁=pt and S₂=rt. The middle two counts in |D| are p+(p+1)r and p+1+r, respectively. Requiring S≥|D| with the same parities gives exactly:
```
t odd,     t≥r+2,     r(t−1)≥p+1.
```
Common cycles at lengths 1 and p³ never help this equality, so a minimum has S₀=pr and S₃=1. The inventories are (S±D)/2, giving the stated site formula. Different r values cannot tie, since 2N/p modulo p is r. For each r the smallest feasible t is unique. The asymptotic follows from r(t−1)≥p+1 for the lower bound, and choosing r near √(p+1) and the least admissible odd t for the upper bound. Dividing every length by p proves the fixed-point-free version, since it scales both quadratic forms equally.

## A lighter tensor still has a sharp first mixed tournament probe

Let W(i) be the powered cycle-count difference at p^i. Here W(1)=p(p−1)r, W(2)=−p²(p−1), and W(0)=W(i≥3)=0. At the first power p, the powered sum inventory has entries S₀+pS₁, pS₂, pS₃. Therefore its quadratic difference is
```
W(1)(S₀+pS₁)+W(2)pS₂ = p²(p−1)r² = pr·W(1).
```
For the usual parity tensor over disjoint primes, both contrasts factor. They vanish whenever a chosen prime is absent and give a nonzero difference in tournament exponent at the product of the selected primes, since every local ratio pr exceeds one. Using the optimal 3,5,7 blocks now needs 31,449,600 sites per side rather than 35,481,600, still first separating at d=105 for the tournament and rank reads. Multiplying every length by 3 makes them genuine odd cycles and first separates at 315. This refinement does not preserve the original all-proper-support Smith torsion-order guarantee: the p=7 local difference has D′(1)≠0.
