# A mixed-parity Pollock null line gives infinitely many four-slot prime corrections

The [all-odd displacement obstruction](https://github.com/eliottcassidy2000/math/blob/d42801c23d2c8d75e544ccf93827af7eebe4a200/research/hadamard-pollock-all-odd-displacement-anisotropic-at-two.md) does not extend to mixed parity. Every integer in the progression **730291 + 4862t**, t≥0, occurs as a tetrahedral difference between two sets of four distinct positive indices having the same sum and sum of squares. Since gcd(730291,4862)=1, [Dirichlet's theorem](https://arxiv.org/abs/0808.1408) gives infinitely many prime corrections. This does not prove either Pollock representation bound.

Let w=(145,60,84), v=(72,-83,-65), and d=(-348,400,315). Use signed odd axis triples V+w and V−w, with V=v+2td. Both dot products w·v and w·d are zero, so the squared norms agree. The axes are odd because v and w have opposite parities coordinatewise. By the [four-slot dictionary](https://github.com/eliottcassidy2000/math/blob/d77039145cdbfa614916435dea0b80fd284cc540/research/euler-pollock-odd-four-slot-hadamard-prime-obstruction.md), the tetrahedral difference is half their product difference, namely w1*w2*w3+Q(V), where Q(X)=w1*X2*X3+w2*X1*X3+w3*X1*X2. Direct calculation gives Q(d)=0, Q(v)=−509, and Q(v+2d)−Q(v)=4862. The base is 730800−509=730291, with residue 991 modulo 4862 and gcd(991,4862)=1.

## Explicit offsets and cap

Apply the even-sign Hadamard rows (+++),(+--),(-+-),(--+) to each axis triple. The doubled offsets are:
```
plus:  ( 213, 221,-259,-175) + 2t(367,-1063,433,263)
minus: (-365, 219,  79,  67) + 2t(367,-1063,433,263).
```
For t≥1, each row has its second entry below its fourth and its fourth below both its first and third. The only possible collision is between columns 3 and 1: their difference is 132t−472 in the plus row and 444+132t in the minus row. Neither vanishes at a positive integer. At t=0 both rows likewise have distinct entries. Subtract the minimum of all eight offsets, divide by 2, and add 1. For t≥2 the minimum and maximum are the minus row's second and third entries, giving exact marked cap 1496t−69. At t=0 the witness is (54,96,290,294) versus (1,217,223,293). The first two moments and the cubic difference were replayed with exact integers at t=0,…,100.

## Finding the direction rather than guessing the prime progression

Eliminate the first midpoint coordinate using w·V=0. For w=(a,b,c),
```
a Q(V) = -bc(V2²+V3²) + (a²-b²-c²)V2*V3.
```
Its discriminant is (a²−(b+c)²)(a²−(b−c)²). Here the form is −(63V2−80V3)(80V2−63V3), so the null ratio V3/V2=63/80 yields d. A rational null direction alone does not suffice for primes: the transverse slope must be coprime to the starting value. This differs from the [absence of fixed congruence obstructions](https://github.com/eliottcassidy2000/abstract-structures/blob/a1c8c297fd8b3fff7f83f895bd7594e46e9fb65a/concepts/curvature-and-duality/pollock-odd-exchange-no-congruence-obstruction.md) when displacement is unrestricted, and does not require any prime-values assertion for [diagonal hexagonal shifts](https://github.com/eliottcassidy2000/math/blob/059cc4e433bb33ccc8bbd6ca35d7f0b7e0b830ac/research/heraclitus-pollock-hexagonal-diagonal-shift-two-prime-branches.md).
