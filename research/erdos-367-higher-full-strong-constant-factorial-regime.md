# Higher full parts: a factorial exact transfer at large depth

Write B_r(x) for the product of the prime powers in x whose exponent is at least r. With k consecutive terms and P their product, [the sharp #367/#935 block conversion](erdos-367-935-sharp-marked-block-conversion.md) treats r=2. The higher-full variants have a closed sharp constant once the threshold exceeds the width's p-adic depth:

```
max_(n≥1) B_r(P)/∏_{0≤i<k}B_r(n+i)
  = (k−1)! · rad((k−1)!)^(r−1),
if k≥2 and r≥floor(log₂(k−1))+2.
```

This is an unconditional comparison of the two observables, not an upper estimate on their common pointwise growth. It applies directly to the higher-full question in [the linked formal reduction](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Erdos367FromAbc.lean).

## Proof

A prime ≥k cannot divide two terms and contributes no discrepancy. At p<k choose a position i with the largest valuation v=v_p(n+i). At every other position j the valuation is at most v_p(|j−i|): if it exceeded that value then v would also exceed it, contradicting the difference. Their valuation sum is at most
```
v_p(i! (k−1−i)!) ≤ v_p((k−1)!).
```
If the full block valuation is below r, its discrepancy is zero. Otherwise only subthreshold individual valuations contribute. The distinguished maximum can contribute at most r−1 (and contributes nothing if v≥r), giving the bound p^(r−1+v_p((k−1)!)).

The same start attains every local bound: take n≡p^(r−1) mod p^r for each prime p<k. At the first position the valuation is exactly r−1. Each positive offset j<k has smaller p-adic valuation, by the stated threshold on r. Thus v_p(n+j)=v_p(j) at every remaining position. Since p<k there is at least one such offset divisible by p, so the total reaches r and every term still contributes its subthreshold valuation to the discrepancy. Multiply over the primes and use CRT to get an infinite progression of attaining starts.

## An exact finite recursion in the remaining regimes

At depth j, 1≤j<r, imagine M consecutive integers after division by p^j. The number H passed to the next level is either floor(M/p) or ceil(M/p). Once that choice is made, the starting residue of the divided block can still be chosen freely at higher digits. Charge j(M−H) for the valuations that stop here. Keep two best scores, one with no term reaching depth r and one with at least one. At depth r charge zero and record whether M is positive. At the first level use a block of M=ceil(k/p) p-multiples (a larger block only adds nonnegative subthreshold scores and cannot undo the total-valuation condition). A score from the no-hit branch is legal only if at least r; a score from the hit branch is always legal. If neither is legal, the local discrepancy is 1. The independent maximizing residues again glue modulo the product of p^r over p<k. This supplies an exact finite answer for every k,r, even below the factorial regime.
