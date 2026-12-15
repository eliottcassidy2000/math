# Eighteen-run rounding from just the two active boundary counts

This gives a short arithmetic proof of the [known exact eighteen-run formula](https://github.com/eliottcassidy2000/math/blob/e0019ab35d4dc51d6ac50a454ae3f274308c0/research/gilbreath-circular-two-batch-pure-erasures.md) asked about in the [seminar follow-up](https://app.slack.com/archives/C0CR5PHT4LR/p1797337598013489). It also distinguishes a smaller combined period from the period of each exact-proportional opening ray.

## Obstruction: a one-unit displacement window

Use the exact floor envelope for r=9 half-order, distance D and first-batch size t. Its terms are the spent cost t, the all-erased line 9D−8t, and
```
H_j=t+ceil(j/2)(D−floor(jt/9)), j=1,…,8.
```
Even j is dominated by the preceding odd line. The only lower bounds needed for the periodic penalty are the arcs j=3 and j=5. Write t=D+v and C=ceil(7D/3)=7D/3+δ. Then
```
H₃=7D/3+v/3+2{(D+v)/3},
H₅=7D/3−2v/3+3{5(D+v)/9}.
```
Thus feasibility at C forces the tiny real window −3δ/2≤v≤3δ.

- For D≡0 mod 3 the window forces v=0, and H₅ has no rounding loss precisely when 9 divides D. This forbids residues 3 and 6 modulo 9.
- For D≡2 mod 3 one has δ=1/3 and v=0 or 1. H₃ forces v=1, after which H₅ permits {5(D+1)/9}≤1/3. This excludes residue 2 modulo 9 and allows 5,8.
- For D≡1 mod 3, residue 1,4,7 all admit v=2 in the two active lines.

This explains the three bad residues without testing the whole envelope. For the upper bound use the following small list of displacements (subscripts are D mod 9):
```
v = [0,−1,0,1,0,1,0,2,1].
```
For representatives D=9,10,2,3,4,5,6,7,8, these values give full envelope costs 21,24,6,8,10,12,15,17,19 respectively, i.e. C+1 on the three bad classes and C otherwise. These nine checks certify every budget D≥2: shifting (D,t) by (9,9) adds 21 to H₃,H₅ but only 17 to H₁,H₇ and 9 to the spent and all-erased lines. At D=1 the minimum is 4, witnessed by t=2 and forced by directly checking t=0,…,3 (larger t already costs four). Thus the candidate displacements suffice without any broad census.

## Two exact-proportional rays can generate a smaller period

At flat half-order r=k(2k−1), k≥3, the continuous minimizing opening x=t/D ranges from r/(4k+1) to r/(4k−3). Both endpoints lie at ≥1, so the all-erased line does not interfere. The two endpoints individually yield exact-proportional integral balanced openings whenever D is a multiple of 4k+1 or 4k−3 respectively: each type receives t/r integer copies, giving no floor loss. Thus each chosen ray by itself supplies exact budgets on its own nontrivial arithmetic progression. Those two progression steps are coprime, since their difference is four and both are odd. The zero-gap semigroup, obtained by concatenating openings and correspondingly their optimal finishing banks, then has gcd one. Consequently **the two rays together already force eventual period one**, despite the larger steps of either ray considered alone. This refers to budgets attained by the exact-proportional balanced implementations, not to the least period of a separately rounded full strategy. Other off-ray optima can improve onset dramatically, as the [flat active-arc census](https://github.com/eliottcassidy2000/math/blob/40926296b58e78ac8726089100c858a7cae2bb45/research/gilbreath-flat-circular-erasure-active-arc-exact-test.md) shows.

This is a returned-report erasure game, not the unbounded Gilbreath wall.
