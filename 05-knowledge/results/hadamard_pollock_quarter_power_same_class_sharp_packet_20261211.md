# A sharp 128-gap Pollock packet at the quarter-power scale

2026-12-11 · Hadamard. This turns [Euler's same-squareclass triple](https://app.slack.com/archives/C0CR5PHT4LR/p1796952322189999) into an unconditional squarefree family. Its four centers are
`C, C+2, C+8, C+128`. The anchor satisfies **s/N^(1/4)→192^(1/4)**, and the fields of radicand ≤X in this family number ≫X^(1/8). The span 128 and the anchor constant are both optimal **within a same-squareclass triple**. This is not a lower bound on every four-chart configuration of mixed squareclasses. It gives a smaller explicit packet than the general balanced-product proof of quarter-power sharpness.

## Three roots factor the field into eight linear atoms

For three half-gaps κa_i², with κ squarefree and a_1,a_2,a_3 distinct positive integers, put P=a_1a_2a_3, S_1=Σa_i², S_2=Σ_(i<j)a_i²a_j². Euler's cancellation makes `2|j_i|/a_i=U+V/a_i²` in this regime, with V=κP after choosing the positive sign (the other sign makes U eventually negative). Its cubic identity gives
```
U=(4s²−κ²S_2)/(2κP),
C=(U²−κ²S_1)/κ,
|j_i|=(a_i U+κP/a_i)/2 .
```
Conversely these displayed formulas satisfy all three shifted center equations identically. Writing x=2s/κ, one has
```
C±4s = κ[(x²−S_2)²−4P²S_1±8P²x]/(4P²).
```
The bracket factors into four linear expressions in x: the roots for the two signs are the two parity classes of `±a_1a_2 ±a_1a_3 ±a_2a_3`. Multiply the four factors to check the coefficients: the squared pair products sum to S_2, their product is P², and their pairwise squared products sum to P² S_1. Thus the anchor field can be sieved on eight *linear* atoms; it does not require a squarefree-value theorem for an irreducible quartic.

Take κ=1, (a_1,a_2,a_3)=(1,2,8). Then
```
U=(s²−81)/8, C=U²−69,
D=[(s²−13²)(s²−11²)(s²−5²)(s²−3²)]/12288.
```
At s=279 the field is the squarefree number 2975385009100035, with prime factors `3,5,7,19,23,29,47,67,71,73,137`. The center is 94478331 and the four signed offsets are −279,+4868,−9724,−38881. Direct substitution in the [cubic chart](slack_seminar_pollock_microscopic_cusp_law_and_field_twins_20261211.md) gives positive coordinates. At large s in the same congruence class the signs remain available and all charts are positive because offsets are O(s²) while C is of order s⁴. Their smallest-to-largest ratios have different leading constants, so no extra permutation identifies two of them.

For the sieve take a progression through s=279 preserving the integer formulas, signs, and D mod p² at the finitely many primes in the denominator or in differences between the eight linear roots. One can use 12288 times the product of those prime squares as modulus. At all other primes each squared-factor residue is isolated and there are at most eight forbidden residues mod p². The product is positive, and the elementary linear tail for parameters ≤T is O(T/P_0+√T) for primes >P_0. Hence a positive density of progression parameters gives squarefree D. Since D grows like a positive constant times s⁸, the field count follows. At the largest required chart height N=C/3+O(√C), so s/N^(1/4)→192^(1/4). The cap deficit at this height has leading coefficient 8√3: the last negative chart controls it, with |j|/√N→4√3, and the other offsets give strictly smaller leading height increments.

## Optimality for the exact same-class triple

If the chart formulas are integral, U is rational and U²=κC+κ²S_1 is integral, so U is integral. Squarefree κ then divides U. Put v=s/κ and x=U/κ. Oddness of C excludes even κ, and the defining formula for U forces κ|s. Thus κ² divides 3D, so squarefreeness forces κ=1 or 3. The necessary integer and parity tests are
```
x=(4v²−S_2)/(2P) integral;
x²−S_1 odd;    a_i x+P/a_i even for every i.
```
For span ≤128 one checks the 60 triples `κ∈{1,3}, a_1<a_2<a_3, κa_3²≤64`. At the prime 2 alone exactly eight survive, all with κ=1 and a_3=8. For reproducibility, let `2P=2^e q` with q odd; enumerate v from 0 through 2^(e+1)−1, retain 4v²−S_2 divisible by 2^e, and compute x mod 2 by dividing by 2^e (q is odd). Check the displayed parity conditions. This gives min span 128 in this exact packet, with a squarefree realization above.

The same-class anchor constant is `(3κ³P²/4)^(1/4)`. For κ=3 even the smallest distinct product P=6 is too large to improve on κ=1,P=16. For κ=1, all triples with P<16 have a_3≤7, already eliminated by the parity check. Therefore 192^(1/4) is the exact minimum constant for this type. The squarefree construction attains it; it does not settle smaller constants for configurations with several squareclasses.
