# All one-defect amplitudes for the first wheel-11 Gilbreath word

This complements [minimum cap versus one defect](https://github.com/eliottcassidy2000/math/blob/1752029e29f3f9de21b6369f4254fa85c98c6bee/research/gilbreath-wheel1155-word-minimum-cap-versus-one-defect.md) and [the two-defect caps](https://github.com/eliottcassidy2000/math/blob/36ac7a065d6e695e2f89ceb8f75275db75ae4629/research/gilbreath-wheel11-first-word-two-defect-exact-caps.md). These results change the allowed maximum actual gap. Here there is no gap cap: the question is exactly which physical repair locations and amplitudes have *any* starting phase through all primes. The [affine phase bound](https://github.com/eliottcassidy2000/abstract-structures/blob/4602a780be8a3da54eed587b9225e722c500eac9/concepts/guarded-computation/gilbreath-wheel-redei-affine-phase-budget.md) is what limits the primes in the location-amplitude ledger.

## One repair is a hinge

For the word 121121211221122112121122121 let σ_j=±1 denote the prescribed half-gap increment sign at unit magnitude; indices j run from 0 to 24. Write x_i=X+2iG+b_i, where b_0=b_1=0 and Δ²b_j=2σ_j. Changing the absolute increment at j from 1 to 1+3t changes b_i by

    6 σ_j t max(0,i−j−1).

This is precisely one hinge: the two affine starting-gap charts agree at its vertex while their slopes differ. At a prime p≠2,3 define A_{j,p} to be the set of t in F_p such that for at least one g in F_p the 27 values

    b_i + 2ig + 6 σ_j t max(0,i−j−1)

omit some residue. This is exactly the local test with both initial parameters free. For absolute residue c=2 the sign is −σ_j, and scaling the whole read by −1/2 maps its amplitude t to the unit chart's t/2. So the local permissible set becomes 2A_{j,p}. More generally the formula with cA_{j,p} holds for positive fixed c coprime to 3 and to p, when the one change is from c to c+3t.

CRT combines the permitted g and start residues. Positivity of actual gaps follows by increasing G in the selected congruence class. At p≥17 no choice of t excludes all affine phases, since n=27<2p−1. This is stronger than just discarding p>27. At p=13 all t survive the explicit hinge test at every j. At p=11 exactly the ten nonzero t survive, **at every j**. Thus the entire all-prime amplitude admissibility is periodic mod **385=5·7·11**, not mod 5005. This discards 13 only for existence with unbounded G; it does not discard it in a bounded gap search.

## Exact minima and densities

Every one of the 25 physical defect locations works with some amplitude. The admissible fractions range from 30/385 at location 18 to 280/385 at locations 1 and 24 (locations are numbered from 1). Across uniformly sampled location and amplitude modulo 385, the admissible fraction is 3230/(25·385) = 646/1925, the same for c=1 and c=2. For example the strictly local t mod 5 and mod 7 sets at location 18 are {0} and {0,4,6}. Together with 11∤t these force the least positive t to be 20 for c=1, versus 5 for c=2.

Here is a self-contained replay recovering every local mask and the claimed global extrema.

    from math import prod
    w = list(map(int, '121121211221122112121122121'))
    sig = [1 if sum(w[i:i+3])%3==2 else -1 for i in range(25)]
    b = [0,0]
    for s in sig: b.append(2*b[-1]-b[-2]+2*s)
    def mask(j,p):
        return {t for t in range(p) if any(
          len({(u+2*i*g+6*sig[j]*t*max(0,i-j-1))%p
               for i,u in enumerate(b)})<p for g in range(p))}
    masks = [[mask(j,p) for p in (5,7,11,13)] for j in range(25)]
    assert all(S[2]==set(range(1,11)) and S[3]==set(range(13)) for S in masks)
    sizes = [prod(map(len,S[:3])) for S in masks]
    assert min(sizes)==30 and max(sizes)==280 and sum(sizes)==3230
    minima = [[next(t for t in range(1,386) if all(
              any((c*x-t)%p==0 for x in T)
              for p,T in zip((5,7,11),S))) for c in (1,2)] for S in masks]
    assert minima[17]==[20,5]

This is a complete amplitude classification for the named word in the unbounded-gap admissibility model. It says neither that the minimized-gap problem is insensitive to 13 nor that any of these configurations occurs on consecutive primes.
