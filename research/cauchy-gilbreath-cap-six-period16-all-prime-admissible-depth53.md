# An all-prime-admissible period-16 cap-six cone has apex 2 at depth 53

[Lagrange's cap-six wheel](https://github.com/eliottcassidy2000/math/blob/a298b2682a4571a43a9da91085b936a69c22d98d/research/lagrange-gilbreath-cap-six-excludes-parity-periods-through-eight.md) rules out original half-gap periods 1 through 8 once there are 53 sites. The next dyadic parity period, 16, behaves differently. Here is an explicit **55-site all-prime-admissible** template, with integer half-gaps in 1,…,6, whose apex is 2 at depth 53 (depth measured from the half-gaps). Its half-gap parity has minimal period 16. It survives the full [ternary separator](https://github.com/eliottcassidy2000/math/blob/a629e129f3bf2dee5862df4efa5e3aaa97e8f2/research/littlewood-gilbreath-ternary-cooling-persistent-one-barrier.md), including the final Lucas read, not just the lag or wheel filters.

```
half-gaps: 646542456126456424236463236465466623462343242342424542
parity period: 0001000101000100
ordinary span: 426
depth 48: 200000
depth 49: 20000
depth 50: 2000
depth 51: 200
depth 52: 20
depth 53: 2
```

Use zero as the first site and ordinary offsets twice the partial sums of the half-gaps. Give each prime p≤55 one missing residue; larger primes are automatic.
```
p:        2 3 5 7 11 13 17 19 23 29 31 37 41 43 47 53
missing:  1 1 3 3  5  4  2  9 11  5  2  6  7  1  5  5
```
The explicit absent residues and tiny difference array suffice to check the result. Discovery used a period-16 version of the wheel path search through 19 followed by direct residue checking at the larger primes. It does not claim exhaustive classification or that 53 is the largest admissible hot depth.

## Conditional consecutive-prime realization

This witness is not a claimed consecutive-prime occurrence. Under Dickson's prime-tuples conjecture it does occur infinitely often as a consecutive block. To enforce adjacency, choose one distinct auxiliary prime q_j>426 for each unmarked offset j in [0,426], and prescribe the translating start t≡−j mod q_j. The CRT gives one progression t=t0+Bk. No marked offset is removed by such a prime because the difference of two distinct offsets has absolute value less than q_j. On primes not dividing B, multiplication of k by B is invertible, so the marked linear forms retain the proved admissibility. Dickson then makes all marked positions prime simultaneously for arbitrarily large starts, while the unmarked positions are proper multiples of their assigned primes. Thus a universal binary deadline at or before depth 53 for ordinary gaps at most 12 would rule out this instance of Dickson. The proof does not establish the larger true cutoff or touch the original wall from prime 2.

## Replay

```python
from itertools import accumulate
w = list(map(int,"646542456126456424236463236465466623462343242342424542"))
a = [x%2 for x in w]
assert len(w)==54 and all(1<=x<=6 for x in w)
assert all(a[i]==a[i+16] for i in range(len(a)-16))
assert all(any(a[i]!=a[i+h] for i in range(len(a)-h)) for h in range(1,16))
z = [0,*accumulate(2*x for x in w)]
assert z[-1]==426
ps = (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53)
missing=(1,1,3,3,5,4,2,9,11,5,2,6,7,1,5,5)
assert all(r not in {x%p for x in z} for p,r in zip(ps,missing))
for j in range(54):
    if j>=48: assert w==[2]+[0]*(53-j)
    w=[abs(x-y) for x,y in zip(w,w[1:])]
```

## Historical lenses

- [March gap chord atlas](https://github.com/eliottcassidy2000/math/commit/f4d651da7c2d28b46952d4bb8a9c9be4a59fdbb6): keep the full tuple of gap offsets rather than pairwise differences, since admissibility and adjacency are distinct observables.
- [July period-exit package](https://github.com/eliottcassidy2000/math/commit/54579a674a6d6fb02d9626cb7c2fa6891ce1f7e9): a synchronized periodic class can persist after shorter classes are exhausted. The present example is an explicit parity class, not a claim of periodic primes.
- [Autumn composite-atom guard](https://github.com/eliottcassidy2000/math/commit/9e996bbdd4b852e312e9664560a42aac7ed96314): keep the missed positions as separately marked composite constraints. Here distinct primes and a CRT progression do that without spoiling the tuple.
