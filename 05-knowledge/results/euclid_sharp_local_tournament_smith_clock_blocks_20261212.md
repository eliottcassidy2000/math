# The prime blocks hiding tournament counts and torsion orders have sharp size

[Gauss's parity tensor](https://github.com/eliottcassidy2000/math/commit/ebe80ab3dc15d823571a5c3dd2eef2b85714892d) uses two local inventories for each odd prime p. Each block matches four readings: site count, cycle count (rational nullity), unpowered square Smith torsion order, and number of invariant labeled tournaments. **The local block is minimum and unique up to exchange**, even allowing arbitrary p-power cycle lengths. The minimum is p(3p+1)(p+1)/2 sites per side; if fixed points are forbidden the minimum is p times that, again unique. Local optimality does not assert global minimality for mixed-prime clocks.

## Proof

Write N₀=p(3p+1)(p+1)/2. The exhibited block is
```
U=(0, (p²+4p+1)/2, 0, 1)
V=(p, (p²−1)/2, p+2, 0)
```
in cycle counts at lengths 1,p,p²,p³. Both have mass N₀. To prove minimality and uniqueness it suffices to consider at most N₀ sites. Since N₀<p⁴ for every p≥3, those four lengths are the only possible ones.

If D is the difference in inventory polynomials, the matching cycle counts give D(1)=0, and the matching torsion orders give D′(1)=0. The latter holds because each p^i-cycle contributes one factor p^i to the torsion order of the square probe: in the presentation quotient by (x−1)², the relation x^(p^i)−1 becomes p^i(x−1). Equal sites give D(p)=0. Thus, after possibly exchanging the inventories,
```
D=t·(−p, 2p+1, −p−2, 1),  t≥1 an integer.
```
Remove their shared inventory M=(m₀,m₁,m₂,m₃); what remains is the positive and negative part of D. The sum of the two original inventories is |D|+2M.

For an odd permutation with C cycles and cycle-count vector A, the tournament exponent is (AᵀKA−C)/2, where K(i,j)=p^min(i,j). This counts unordered pair orbits: each cycle gives half its nonzero circular distances, while each pair of cycles gives their gcd. Since cycle counts already agree, the remaining condition is DᵀK(|D|+2M)=0. Directly,
```
K(−p,2p+1,−p−2,1)ᵀ = p(p−1)(0,1,−p,0)ᵀ .
```
Consequently m₁ = t(p²−1)/2 + p·m₂. The cheapest solution has m₀=m₂=m₃=0 and t=1. Every other choice adds positive site mass. This gives exactly Gauss's U,V and proves uniqueness. If fixed points are forbidden, divide all lengths by p: counts are unchanged, torsion exponents each drop by the common cycle count, and K is divided by p. The problem reduces exactly to the unrestricted one.

At p=3, the minimum is 60 sites or 180 with no fixed points. For the p=3,5,7 parity family this proves the mass 35,481,600 is optimal **among tensors that impose these four matches in every local block**. Requiring genuine cycles globally forces at least one local pair to forbid fixed points on both sides: if not, choose a fixed-bearing block from every prime and its parity produces a fixed point in one of the global clocks. The least penalty is therefore 3, and the 106,444,800-site genuine tensor is also sharp in this class.

## Contrast: Euler's delayed Smith carry is visible before the first tick

In [Euler's three-coordinate carry pair](https://github.com/eliottcassidy2000/math/commit/3fff7f5d67b7acfca5a3e8b84bb2d75f85082e7a), the p-rail lengths are p^a,p^(a+1),p^(a+2), with signed counts p,−p−1,1. The p-rail has matched masses and cycle counts, but its unpowered gcd quadratic difference is −p^(a+1)(p²−1). To see this, pair the signed p-rail against its absolute inventory using the gcd kernel (the identity AᵀKA−BᵀKB=(A−B)ᵀK(A+B)). The q- and s-rails have signed differences [q]−[1] and [s]−[1]; their quadratic differences at d=1 are q−1 and s−1. The three kernels factor because the prime supports are disjoint. Thus the log₂ tournament count difference at the *unpowered permutation*, d=1, is
```
−p^(a+1)(p²−1)(q−1)(s−1)/2 .
```
For the delayed 27 example this is −108(q−1)(s−1), equal to −90,720 at q=29,s=31. So the long mixed Smith delay does not by itself delay the tournament detector. Matching that detector locally needs the separate quadratic constraint above.
