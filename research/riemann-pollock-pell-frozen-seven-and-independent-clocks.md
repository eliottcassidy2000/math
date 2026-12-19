# A frozen 7-clock and independent pairing obstructions for pinned Pollock cubes

This extends [Hadamard's nonpaired Pell family](hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md), using the named-clock distinction (keep the valuation, not just the hit bit) and the [FCC/BCC shell distinction](riemann-pollock-dual-solid-pythagorean-switch-gap-spectrum.md). The density here is in iteration number of one Pell orbit, not among integers.

Take (k,L)=M^n(43,157), M=[[241,66],[880,241]], m=5k. The orbit satisfies 40k²−3L²=13 and gives five distinct positive shifted tetrahedral indices by Hadamard's construction. The root m is odd and prime to 3. In the pinned FCC chart a paired solution would require N=(25k²+5)/6 to be a sum of two squares. Thus an odd valuation at any prime 3 mod 4 precludes pairing. For the primes below we can use f(k)=25k²+5 in place of N.

## The frozen phase

Modulo 7 the state has period 3, and f vanishes only at n=1 mod 3. In that phase the state has L=0 mod 7 and f(k)=7 mod 49. Moreover M³=I+7[[0,6],[3,0]] mod 49. Hence on the entire phase the first coordinate stays fixed mod 49 and the valuation is exactly 1. This is not a regular digit-by-digit lift. The norm equation explains the distinction: a simultaneous f(k)=0 and L=0 mod an odd prime other than 3 and 5 forces 40k²=13 and 5k²=−1, so that prime divides 21. At 7 the tested first-coordinate derivative vanishes; at every other prime in the table L is nonzero at each hit.

## Independent clocks

In each row t is the period of the state mod p. Matrix entries b,c below give M^t=I+p[[0,b],[c,0]] mod p². The derivative list gives 50kbL mod p at the hit phases in order. These data are directly reproducible by multiplying 2-by-2 matrices modulo p² and checking f on the first t states.

| p | t | hit phases | b,c | derivatives |
|---|---|---|---|---|
| 7 | 3 | 1 | 6,3 | 0 |
| 23 | 3 | 0 | 11,1 | 22 |
| 67 | 17 | 0 | 7,4 | 28 |
| 107 | 53 | 21,24 | 7,22 | 34,73 |
| 163 | 41 | 28 | 34,73 | 103 |
| 347 | 173 | 44,135 | 240,77 | 89,258 |

For each nonzero-derivative phase n=r+t j, incrementing j by p^a changes f by p^(a+1) times this unit modulo p^(a+2), for every a≥0, by the binomial expansion of (M^t)^(p^a). Thus inside that phase, exactly one class modulo p^a has valuation at least a+1. Summing the exact valuation probabilities over odd valuations gives p/(p+1) inside the phase. The 7 and 23 hit phases are disjoint, so their combined obstruction frequency is 1/3+23/72=47/72.

The other four clocks have masks at depth s depending only on the iteration residue modulo t p^s. These moduli are pairwise coprime and coprime to 3·23^s; hence at each finite depth the survival proportions multiply exactly by CRT. The exceptional tails tend to zero, bounded by the sum of the proportions with valuations above the truncation. With h the number of hit phases in a row, the exact proportion excluded by this six-prime test is therefore

    1 − (25/72) ∏_{p=67,107,163,347} (1 − hp/[t(p+1)])
      = 1 − 58570573339822500/192860375254345728
      ≈ 0.6963058209205537.

This is a lower bound for the proportion of orbit points with no paired pinned representation (or for the lower density if the total density is not known). It is not a classification of surviving points, new density among cube roots, or a proof of Pollock. The already existing signed FCC witness is unchanged.
