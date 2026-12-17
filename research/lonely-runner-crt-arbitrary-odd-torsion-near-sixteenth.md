# Any odd Smith defect occurs arbitrarily near the sixteenth threshold

The [endpoint winding calculation](https://github.com/eliottcassidy2000/math/blob/1e30b28bf26d59c083f874848c3b75be076af61a/research/lonely-runner-crt-interval-mask-smith-by-winding.md) gives isolated arithmetic defects at exactly the sixteen-runner radius. If the radius is allowed to approach that threshold, there is a uniform explicit family realizing every odd defect, with only one nonunit Smith slot.

Let k≥3 be odd. Set L=8k+1 and let P≥L be any integer coprime to L such that Pk is odd (for example P=L+2 when k is odd; P need not be prime). On the CRT grid modulo PL use the strict bad arc at radius ρ=k/(2L). Then the unit-runner mask has full column rank L over Q and Smith factors
```
1 repeated L−1 times, then k.
```
In characteristic ℓ the rank drops by exactly one iff ℓ|k; over Z/ℓ^r the last channel costs v_ℓ(k) places. In particular every odd prime and arbitrarily deep odd prime powers can cause a loss invisible modulo two. The radius is 1/16−1/(16L), approaching 1/16 from below. This is not a fixed-radius family.

## Exact proof without elimination

The integers satisfying the strict criterion are exactly −(Pk−1)/2 through +(Pk−1)/2: there are exactly Pk, since P and k are odd. Each residue modulo P occurs exactly k times. After changing the column coordinate by P⁻¹ mod L, the matrix contains all cyclic intervals of length k, possibly with duplicates. Indeed take row representatives from the first P consecutive integers of that bad interval. Their quotient coordinate starts are the residues of those same integers times P⁻¹ mod L. Since P≥L and P is a unit mod L they hit every column.

Each row is therefore a length-k edge. The graph of distinct rows is the single directed cycle given by the step k, since gcd(k,8k+1)=1. Its winding is k (there are L steps of length k), and repeated edges add no other windings. The [primitive-tree winding rule](https://github.com/eliottcassidy2000/math/blob/1e30b28bf26d59c083f874848c3b75be076af61a/research/lonely-runner-crt-interval-mask-smith-by-winding.md) gives the asserted list. Equivalently, subtract adjacent rows to generate coordinate differences e_i−e_(i+k); these generate the full zero-sum integral lattice. Any one interval then has coordinate sum k, so the row lattice is exactly the inverse image of kZ under coordinate sum. This also shows explicitly what the one-read all-ones repair does: replacing this congruence by the joint sum k and L gives gcd(k,L)=1.

This variation takes the [marked Smith separation](https://github.com/eliottcassidy2000/math/blob/0985fb52922d18a0a48ef85a24f2f0436189519e/research/lonely-runner-four-coset-tensor-smith-dyadic-loss.md) seriously: two CRT registers have joint integral defects even when complex rank and mod-two rank are maximally uninformative. It uses an exact integer tensor, not a result about simultaneous approximations or the unrestricted Lonely Runner Conjecture.
