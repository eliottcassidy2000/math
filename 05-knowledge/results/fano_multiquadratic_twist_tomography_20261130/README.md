# Three twists become a Fano plane, then fifteen channels

This extends [the Cullen–Woodall rank-four example](../cullen_woodall_keller_torsion_rank_20261130/README.md).
All rank claims here are **Mordell–Weil lower bounds**, not BSD or GRH
claims. The exact replays use rational arithmetic and finite-field
point counts.

## 1. A full tower from two more right-triangle areas

Use E_d: y²=x³−d²x, so E_d is the d-twist of E_1. For independent
positive squareclasses d_i and K=Q(√d_1,...,√d_m), the rank over K is
the sum of the ranks of the 2^m twists indexed by subset products,
including the base. Indeed the rationalized Mordell–Weil group
splits by sign character, and the isomorphism from the twist
identifies its rational directions with the corresponding summand.
For the general classical technique see [Silverman](https://www.math.uci.edu/~asilverb/bibliography/ranksQt.pdf).

In the previous example the generators are 7 and 65, with certified
increments 1,2,1 for 7,65,455. Now adjoin √30 and then √22. The labels
are independent: 30 introduces the prime 3, 22 introduces 11, and
65 and 7 are independent. Reduction of subset products to squarefree
representatives gives the new cosets
~~~
30, 210, 78, 546;
22, 154, 1430, 10010, 165, 1155, 429, 3003.
~~~
The first coset includes 210=2×105=14×15, but its role here is specific:
it is the product of the 30 and 7 characters and its rank witness is
a right triangle, not the integer's factorization alone.

A compact certificate table:
  
| d | m,n |
|---:|:---|
| 30 | 3,2 |
| 210 | 5,2 |
| 78 | 26,1 |
| 546 | 7,6 |
| 22 | 50,49 |
| 154 | 9,2 |
| 1430 | 128,117 |
| 10010 | 22,13 |
| 165 | 16,11 |
| 1155 | 11,4 |
| 429 | 12,1 |
| 3003 | 52,25 |

Each Euclid triangle has area m n(m²−n²)=d s². The elliptic point is
(x,y)=(dm/n,d²s/n²). Direct substitution proves the equation, and
Nagell–Lutz proves nontorsion: for each displayed point either it
or its double has a nonintegral coordinate, or its y² fails to
divide 64d⁶. The replay enumerates those checks. The previous
2-descent check supplies two independent directions in the 65
character. Directions in distinct characters are independent.
Thus:
~~~
rank E_1(Q(√7,√65))              ≥ 4
rank E_1(Q(√7,√65,√30))          ≥ 8
rank E_1(Q(√7,√65,√30,√22))      ≥ 16
~~~
All fifteen nontrivial characters in the top field have a nonzero
direction, and 65 carries two. The underlying elliptic 2-torsion and
its Keller slice in the prior note see no change.

## 2. Rank tomography on the Fano plane

In the octic case the seven nontrivial characters are the points of
PG(2,2), and the seven biquadratic subfields are its lines. This is
an incidence dictionary, not just the number seven: the characters
visible over the subfield fixed by an involution g are exactly those
with χ(g)=+1. They form a two-dimensional binary subspace including
zero, so it contributes three nonzero labels.

The formula extends to m≥2. Let h_χ be the rank of the χ twist for
χ≠0, and b_H the rank over the index-two subfield belonging to
hyperplane H, minus the base rank. The same construction works for
any Galois-stable certified subspace, if one takes dimensions there
instead of actual ranks. Put
~~~
s=2^(m−1)−1,       t=2^(m−2)−1,       R=Σ h_χ.
b_H = Σ_(χ∈H, χ≠0) h_χ
R   = (Σ_H b_H)/s
h_χ = (Σ_(H containing χ) b_H − tR)/(s−t).
~~~
Every point lies on s hyperplanes and every pair on t. The last
identity sums the hyperplane readings through one point, leaving
one extra weight s−t on it. For the Fano plane the correction is
divide by 2 after subtracting R. In the octic certificate the
seven dimensions after subtracting the base are 4,3,3,4,4,3,3
in the replay order: the three heavier lines meet at the 65 point.
This is *exact for the certified subspace*, not a census of the
entire group. Compare the different, already-unlabelled loss of
information in the repo's
[Fano and four-seam decoder](../moore_fixed_order_spectra_20261124/FANO-AND-FOUR-SEAM-DECODER.md).
Here one needs the labeled incidences, not merely seven sizes.

## 3. What local probes can and cannot read

At a common good unramified prime p the signed trace satisfies
a_p(E_d)=χ_d(p) a_p(E_1). Every even power sum of the Frobenius
eigenvalues is twist-independent. In particular a_(p²)=a_p²−2p
sees no sign. Over a transformed field, residue degree two has
this same effect. This is why switching from signed traces to
absolute traces, or retaining only the 2-torsion fiber, loses the
twist signal. It does not lose everything: the signed trace at a
prime in Frobenius class g realizes the entire Walsh row
(χ(g))_χ scaled by a_p(E_1).

The replay finds an explicit sixteen-prime bank through 269 for the
top field, one prime per sign pattern. They are all 1 mod 4, so
a_p(E_1) is 2 mod 4 by rational full 2-torsion, hence nonzero. The
sixteen normalized rows have pairwise zero inner products. Thus
they recover arbitrary linear weights on the labeled twist channels,
if the measurement is the weighted sum of signed traces. They do
**not** recover ranks from individual traces. The arithmetic agrees
with the sign-vs-square distinction in the
[Gaussian permanent phase probes](../gaussian_permanent_poset_cycle_signal_20261130/FOLLOWUP.md)
only at the level of which observables cancel a sign, not as a
complexity reduction.

### A finite set of primes can be made silent, even for unbounded rank

Fix any finite set S of rational primes, and choose an even A≥2
divisible by every prime in S. Choose B>A with B≡1 mod A and set
d=B⁴−A⁴. Then d is a square in every Q_p for p∈S: for odd p it
is a nonzero fourth power modulo p, and at 2 it is 1 mod 16.
The twist E_d has the rational point
~~~
x=d B²/A²,     y=d² B/A³.
~~~
It satisfies E_d by substitution; x is nonintegral since d and B
are units at primes dividing A. Nagell–Lutz makes it nontorsion.
At each stage choose a fresh odd q not dividing A or any previous d
and impose B≡A+q mod q² in addition to B≡1 mod A. Then
B⁴−A⁴≡4A³q mod q², giving valuation exactly one and a new independent
squareclass. This reuses the prior Cullen–Woodall fresh-prime
mechanism with a fourth-power difference chosen so the elliptic
point is automatic.

For any m, the resulting multiquadratic field of degree 2^m splits
completely at all prescribed primes, yet E_1 gains at least m
independent directions, one from each basis character. Equivalently,
all the selected twists are locally isomorphic to E_1 at the
prescribed places, not just equal in one trace calculation. Hence
a finite bank of local isomorphism types cannot bound rank gain
across this varying-degree tower. This is **not** unbounded elliptic
rank over Q or even rank unbounded in these fixed degrees. In fact
the rank-sum rule shows that unbounded rank of a fixed base curve
across degree-four biquadratic fields would imply unbounded ranks
among its twists over Q. Nor does the construction force every
product character to have a positive rank at arbitrary m. The
small explicit tower succeeds at that stronger task only through
the verified top field.

Replay: [check.py](check.py), [receipt](receipt.txt).
