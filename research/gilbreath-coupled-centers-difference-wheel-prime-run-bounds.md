# Upper bounds for coupled four-phase prime runs

**Unconditional exclusion for actual prime blocks; wheel sharpness only.** This addresses the [Slack prime-run request](https://app.slack.com/archives/C0CR5PHT4LR/p1797464192363619) and complements the [single-center exponent](https://github.com/eliottcassidy2000/math/blob/914f2b424cae6fa24c772771824828618a679322/research/gilbreath-four-phase-sharp-primorial-exponent-one-third.md). The new variable is the *difference between centers*, not between the physical starts of two rails.

Use the named four-phase half-gap word `g,g+d,g,g−d`, with g>d>0. Its ordinary offsets are
`8g j + (0,2g,4g+2d,6g+2d)[i]` for index `4j+i`. Let C_p(n,d) be the set of g mod p for which the first n offsets miss a residue modulo p. If all labeled integers are primes greater than p, their center belongs to C_p. No consecutiveness assumption is needed for this upper-bound direction.

## Difference-wheel theorem

For a finite bank of center displacements B (containing zero) and a fixed common d, all n-label templates can be simultaneously wheel-admissible with centers g+B iff every odd p≤n satisfies
`intersection over b in B of (C_p(n,d)−b) ≠ empty`.
To impose 15|g, restrict the p=3,5 intersection to zero and require 15|b if all centers must satisfy the same rule. Necessity follows prime by prime; sufficiency follows by CRT and adding a large multiple of the product to g. Primes >n cannot be covered by any one template. The starts of the different templates need not agree. For two centers with difference Δ the condition is exactly Δ in C_p−C_p, not just divisibility by primes with C_p={0}. Individual admissibility plus Dickson and CRT omission of internal offsets would realize each selected template consecutively; this is conditional, not a construction of actual prime witnesses.

For n=4m, a center nonzero modulo p has its first two lanes equal to two length-m arithmetic intervals after division by 8g. Their starts differ by 4⁻¹ mod p, of circular distance a_p=floor((p+1)/4). They already cover all p residues when m≥p−a_p. Thus p then divides every center that realizes an n-label prime block above p. In particular it divides each pair difference, and any integer linear combination of those centers. This two-lane argument works at every rotation, since each complete period contains a pair separated by 2g cyclically. Moving the adjacent pair across the cycle adds or subtracts one lane step; for a rotation where one g edge crosses the period boundary, the other g edge does not. For n not divisible by four truncate to 4 floor(n/4). For equal-length blocks above the tested primes and Δ≠0, one gets
`log |Δ| ≥ (1/3+o(1)) n` by the prime number theorem. More precisely the product of eligible primes below both starts divides Δ. The finite rule is useful even when n is small. Unlike the single-center bound it is independent of the sizes of the centers. The exponential rate for the minimum wheel-admissible difference is sharp at fixed d coprime to 15: the cited centered-mask CRT proof finds a positive-density-in-the-local-product supply, of size exp(ε n−o(n)) in a multiplier interval of length exp(ε n), so at least two distinct admissible g occur in that interval times the forced primorial. Let ε decrease. This last sharpness is about wheel-admissibility only.

## Exact example: amplitudes one, centers 15 apart

All centers are multiples of 15. At p=7 the allowed center residues are:

| n | C_7(n,1) |
|---:|---|
| 8 | 0,1,2,3,4,6 |
| 10 | 0,1,3,4,6 |
| 12 | 0,1,3,4 |
| 16 | 0,3 |

Spacing 15 is spacing 1 mod 7. These four rows have longest cyclic consecutive runs 6,3,2,1 respectively. In particular 15 is not in C_7(16,1)−C_7(16,1), even though 7 does not yet force every single center to be zero. For k=2,3,4–6, or ≥7 arithmetic centers, the sharp common *wheel-admissible* lengths are respectively 15,11,9,7. Corresponding first centers for k=2,3,4,5,6 are 45,90,15,90,90. At n=7 all seven center residues pass mod 7, so first center 15 works for arbitrary finite k. The same numbers are unconditional upper bounds for actual prime runs with all starts >7. The lower examples are integer offset templates, not actual prime blocks.

Replay, including all needed primes at the lower witnesses:
```python
def C(p,n):
    return {g for g in range(p)
            if len({(8*g*(i//4)+(0,2*g,4*g+2,6*g+2)[i%4])%p
                    for i in range(n)}) < p}
for k,n,g in [(2,15,45),(3,11,90),(4,9,15),(5,9,90),(6,9,90),(7,7,15)]:
    assert all((g+15*j)%p in C(p,n)
               for p in [3,5,7,11,13] if p<=n for j in range(k))
    assert not any(all((x+j)%7 in C(7,n+1) for j in range(k))
                   for x in range(7))
assert len(C(7,7))==7
```

The mechanism is the inverse of the shared-factor argument in the three-wrap square-strip argument: nearby affine centers cannot share an unbudgeted prime divisor. Three further lenses for using it are the marked-pair difference set (the missing mode in an unmarked tournament quotient), the cyclic walk of an arithmetic bank (rather than a histogram of wheel residues), and the transfer from equality of two clocks to a gcd on their difference (as with physical marked Collatz tables). None needs an inference from an admissible run to a real one.
