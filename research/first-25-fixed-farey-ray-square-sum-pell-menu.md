# Keep the same Farey ray: the complete first-25 square-sum menu

The [all-edges quartic test](https://github.com/eliottcassidy2000/math/blob/dbb4448e679c66160c557e70c3455cbb6e18b4a3/research/cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md) fixes the square total and finds all allowed norm pairs. Instead fix a **primitive ray** u with hexagonal norm A, and ask whether that very ray can ever be part of a square-sum edge. Among the six primitive norm shells through 25, two have no partner at any height, and norm 19 has its first partner at **81,777**, not just beyond the first-25 picture.

| ray u | A | first partner norm | least square root k | outcome |
|---|---:|---:|---:|---|
| (1,0) | 1 | 3 | 2 | exactly one partner norm |
| (1,1) | 3 | 1 | 2 | infinitely many |
| (2,1) | 7 | 93 | 10 | infinitely many |
| (3,1) | 13 | none | — | excluded at 7 |
| (3,2) | 19 | 81,777 | 286 | infinitely many |
| (4,1) | 21 | none | — | excluded at 19 |

The [hexagonal Farey orbit atlas](https://github.com/eliottcassidy2000/math/blob/97bdb03e3aab2819192d8379677b293619669bc3/research/first-25-farey-reflection-and-square-sum-seams.md) shows that each of these norm shells is a single projective symmetry orbit, so the table covers every primitive ray through 25. For arbitrary norms with more than one orbit the named residue below, rather than A alone, specifies the exact test.

## The same marked Pell chart serves every ray

Choose a determinant-one partner v₀. All other partners after normalizing the sign are v₀+t u. If b is the polar coefficient of u and v₀, their polar coefficient is S=b+2At. The squared-norm sum is k² iff

    S² − A Y² = −(4A²+3),   S=b mod 2A,   Y=2k>0,   k²>A.

The congruence is enough to reconstruct the actual pair: set t=(S−b)/(2A), and the Gram determinant 3 gives Q(v₀+t u)=k²−A. This is a *single* marked norm test across all heights.

If A is a square, the norm equation factors into a finite set of integral factor pairs. At A=1, the factors (Y−S)(Y+S)=7 give only k=2. At every nonsquare A, choose any positive integral Pell unit ε>1 with norm one. If one marked element exists, a sufficiently high positive power of ε that is 1 mod 2A preserves the pins and raises the height, giving infinitely many partners.

For the exact decision reduce the positive element S+Y√A, of norm −L with L=4A²+3, by multiplying by powers of ε into [√(L/ε),√(Lε)). If ε=u₀+v₀√A, all representatives in that interval obey |S|≤√(L(u₀−1)/2), Y≤√(L(u₀+1)/(2A)). Enumerate that small rectangle and read each resulting orbit modulo 2A, rather than searching unbounded partners.

## Exact six-shell checks

A=13 has L=679=7·97; 13 is nonsquare mod 7. The norm equation mod 7 forces S and Y both divisible by 7, contrary to the valuation-one right side. At A=21, L=1767=3·19·31 and the same test applies at 19, since 21=2 mod 19 is nonsquare.

For A=7, take ε=8+3√7. The bounded rectangle has only S=±12,Y=7. Using u=(2,1), v₀=(1,1) makes b=9. The minus seed hits the pin at j=1 and at j=−1 with Y=20 and Y=92; the plus seed never hits. For A=19, take ε=170+39√19; the rectangle has only S=±42,Y=13. Using u=(3,2), v₀=(1,1) makes b=15. The plus seed hits at j=−1 and j=1 with Y=572 and Y=3848; the minus seed never hits. In both cases the unit swaps coordinate parity mod 2, so even j are excluded. Its squared action fixes S mod 2A (the cross coefficient is a multiple of 2A and 2u₀²−1=1 mod 2A), so the j=1 check suffices for all odd j. Along powers j≥1 or j≤−1, Y=(α+L/α)/(2√A) grows away from its minimum at α=√L, so checking those two nearest permitted exponents proves the minima. The rectangle enumeration uses respectively Y≤11 and Y≤80. For A=3, the old k=2 witness is minimal since k is even and positive.

At the norm-19 minimum the visible pair is (3,2) and (−197,−131), determinant one. Its polar coefficient is −2493, and 19+81777=286². This is the same distinction as the [marked Collatz norm test](https://github.com/eliottcassidy2000/abstract-structures/blob/b0645d61b806501b294b24714c1aae9f993c5708/abstract-concepts/collatz-square-mark-110-all-height-unit-obstruction.md): a norm equation and a named integral phase are different tests. Here both can be solved over all heights because the reduced unit window is small.
