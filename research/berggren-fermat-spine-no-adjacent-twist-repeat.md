# Adjacent Fermat rungs can never have the same orientation twist

Let Q(t)=3t⁴−16t³+30t²−32t+27 and t_j=2^(2^j), starting at t₀=2. Write D_j for the positive squarefree part of Q(t_j), so −D_j is the unique squarefree twist with a rational point at this specified rational parameter. The earlier [fixed-twist cutoff and moving prime fences](https://github.com/eliottcassidy2000/math/blob/4c77540562a29847131e9cd1865ed0d429769d1f/research/berggren-minus-three-twist-fermat-spine-cutoff.md) and the [mod-40 classification](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md) give an exact no-repeat test for one step.

**Claim.** D_j differs from D_(j+1) for every j≥0.

If D is common, it divides Q(t_j) and Q(t_j²), hence the integral polynomial resultant

    Res(Q(t),Q(t²)) = 353705647124736 = 2^8 · 3^6 · 563 · 1201 · 2803.

The last three factors are prime by trial division through their square roots. All t_j are even, so Q(t_j) is odd. By the mod-40 law the common D is 3 or 27 mod 40. Among squarefree odd divisors of the resultant that test leaves exactly

    3, 563, 3603, 676163, 2803, 4734267, 3366403, 5685854667.

Their residues modulo 7, respectively, are 3,3,5,5,3,6,5,3. None is a square. Squaring alternates 2 and 4 modulo 7, so exactly one member of every adjacent pair is 4 modulo 7. At that member Q(4)=123=4 mod 7, so the common D must be a nonzero square modulo 7. Contradiction.

## Exact replay of the resultant and finite tests

```python
from itertools import product
from math import isqrt
q = [27,-32,30,-16,3]           # ascending powers
p = [27,0,-32,0,30,0,-16,0,3]
A = [[0]*12 for _ in range(12)]
for i in range(8):
    A[i][i:i+5] = q
for i in range(4):
    A[8+i][i:i+9] = p
old = 1
for k in range(11):
    pivot = A[k][k]
    for i in range(k+1,12):
        for j in range(k+1,12):
            z = pivot*A[i][j] - A[i][k]*A[k][j]
            assert z % old == 0
            A[i][j] = z//old
    old = pivot
assert A[11][11] == 2**8 * 3**6 * 563 * 1201 * 2803
for p0 in [563,1201,2803]:
    assert all(p0%i for i in range(2,isqrt(p0)+1))
for bits in product((0,1),repeat=4):
    D = 1
    for b,p0 in zip(bits,[3,563,1201,2803]):
        D *= p0**b
    assert D%40 not in (3,27) or D%7 not in (1,2,4)
```

The result concerns the named orbit over the integers. It does not assert that all rung twists are pairwise distinct or decide whether any prescribed twist occurs at a nonadjacent pair of rungs.

The independent [triangular witness proof](https://github.com/eliottcassidy2000/math/blob/55a9cd9709719fc5124917338cbeba0e9fc53d74/research/berggren-fermat-spine-independent-orientation-squareclasses.md) is stronger: no repeats at any lag, via square-class independence.
