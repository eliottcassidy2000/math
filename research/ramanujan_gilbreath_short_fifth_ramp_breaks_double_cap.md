# A short fifth ramp beats the double-cap line on infinitely many caps

The obstruction to [five **equal** unit-floor ramps](https://github.com/eliottcassidy2000/math/blob/ab8d06eb971094fe0fd04c2fb43be72107046dbd/research/gilbreath_double_quadratic_mountain_pell_cold_delay_20261214.md) does not forbid a shorter fifth ramp. Complementary to [uniform four-ramp delays](https://github.com/eliottcassidy2000/math/blob/ead082404326d9e9dab447d1a0028cbb9e248313/research/gilbreath_four_ramp_dilated_pell_all_caps_20261214.md) and the [signed-center atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/465b27686de6a130f88fd488e9bf475b74e473be/abstract-concepts/pell-norm-separation-of-opposed-quadratic-charts.md):

**Result.** At cap B=4072 and on an unbounded Pell subsequence, an all-prime-admissible gap strip has **2B+1 exact step-two comparisons**, then a hot half-difference of 4. In this particular Pell progression, the fifth ascent cannot be lengthened by another step: modulo 17 it would touch the only unused residue. This is not occurrence on the actual prime tape.

## Witness and lift

Let C_b = (2,4,…,2b,2b−2,…,4). Take two copies and append (2,4,6,8,10,12,20), with b=2036. Before the last gap there are 4b+2 gaps, so 4b+1 cold comparisons, followed by the hot half-difference (20−12)/2=4. The direct prime-wheel replay at the foot checks the seed. After gap 12 the cumulative offset is 0 modulo 17 and the residue 14 is the unique hole. The hot gap 20 is safe there, but the next cold gap 14 would fill the wheel.

For the lift keep z=5654 and start at (y,b)=(1093,2036). Then y²−8b²=−(z²+3), or 8b²−3=y²+z². Multiplication of y+b√8 by 3+√8 gives the integral recurrence (3y+8b,y+3b), determinant 1. Let M be the product of the primes up to 1024. The recurrence is invertible modulo M and some positive power fixes (y,b) modulo M. Repeating that power gives infinitely many increasing b with the same small wheel phases. Indeed at p≤1024 all four long charts are already complete as quadratic images, so their images and the five short new offsets plus the hot endpoint depend only on b modulo p.

For p>1024 put L=2(b²−1) and E=2b². The four long chart centers are −1/4, E+1/4, L−1/4 and L+E+1/4, with signs +,−,+,−. At an inert prime (p≡3 mod 4), the prohibited opposite collisions ask that p divide one of 4b²+1, 5, 8b²−3. The first is a circle norm that cannot vanish, the second is smaller than p, and the last is y²+5654² with 5654=2·11·257, so it cannot vanish at an inert p>1024. At split primes repeated centers can be merged harmlessly. After merging any equal compatible centers the number of holes left by the long charts is at least p/16−17√p/16−4, using the expansion of at most four quadratic-character indicators and [Weil's character bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/). This lower bound is more than six for p>1024. Hence the five extra fifth-ascent offsets and the hot endpoint leave a hole. Modulo 17 the phase is unchanged, including the obstruction to a seventh step.

This separation gives a useful decomposition: first protect the opposing long-chart seams globally; then charge each *individual* short-ramp offset against leftover local holes. The short chart need not be a complete quadratic image. Both the obstruction and success are invisible in the interior binary Rule 90 row, which sees only the constant run of ones.

## Direct replay (Python 3)

```python
from math import isqrt

def primes(n):
    return [p for p in range(2,n+1)
            if all(p%d for d in range(2,isqrt(p)+1))]

b = 2036
C = list(range(2,2*b+1,2)) + list(range(2*b-2,2,-2))
S = [0]
for g in C+C+[2,4,6,8,10,12,20]:
    S.append(S[-1]+g)
assert max(C)==4072 and len(S)-3==8145
assert all(len({x%p for x in S})<p for p in primes(len(S)))
assert set(range(17))-{x%17 for x in S[:-1]}=={14}
assert (S[-2]+14)%17==14 and S[-2]%17==0
assert 8*b*b-3==1093**2+5654**2
```
