# Rule30 ambient offspring laws: exact first two generations and critical baseline

Rotation 116/223, 000090 tree 860bb8bdab87e45cbe018677ffab7f7085bc0c04. Manifest title only, independent public mathematics.

## Exact first-generation law for every temporal width P
Choose (a,b) uniformly among period-P binary column pairs with even |a OR b|, so the next cyclic difference equation D c=a OR b has two complementary solutions. Let Y be the number of these two children which are themselves internal (can extend one further column). Set R=2^P+(-1)^P, and N=2^(P−1) R be the number of initial pairs.

For **even P** the exact probabilities are
```
 Pr(Y=0)=(R−3)/(4R),
 Pr(Y=1)=(R−1)/(2R),
 Pr(Y=2)=(R+5)/(4R).
```
For **odd P** they are
```
 Pr(Y=0)=(R−1)/(4R),
 Pr(Y=1)=(R+1)/(2R),
 Pr(Y=2)=(R−1)/(4R).
```
In particular for even P the internal skeleton's mean offspring is 1+2/R; for odd P exactly1. This converges to the critical Binomial(2,1/2) law, **not** an independence theorem for successive states.

Proof: count oriented children (a,b,c), where b is supported on the transitions of c and each position b=1 gives two independent predecessor a choices. Transfer on states c_t∈{0,1} has unsigned matrix U=[[1,3],[3,1]], trace U^P=4^P+(-2)^P=2N. The signed weight (-1)^|b OR c| gives matrix V=[[1,-1],[-3,-1]], eigenvalues ±2. Thus a uniformly chosen child is internal with probability 1/2+1/R when P even, 1/2 when P odd. Weight (-1)^|b| gives [[1,-1],[-1,1]], with trace 2^P. The parity difference between the two children's solvability bits equals |{t:b_t=0}| mod2. This gives Pr(Y=1)=(1−(-1)^P/R)/2, and the other two probabilities follow from the mean. Direct brute force P1…8 verified all counts, including P8 counts8128,16384,8384 of32896 initial parent pairs.

## Exact second-generation law
Let q_P(h) be the probability that a uniformly chosen oriented child of that uniform internal parent can extend h more columns (q_P(0)=1). The first-generation formula above gives q_P(1). There is a closed transfer formula for q_P(2), requiring no enumeration over all 2^(2P) initial pairs.

Introduce next column d with Dd=b OR c. In a transition (c,d)→(u,v) across the temporal cyclic row, permit b∈{0,1} provided b≤c XOR u and b OR c=d XOR v, weighting by 2^b. The two prospective grandchildren are (c,d) and (c,not d). Let S=(-1)^|c OR d|, T=(-1)^|c OR not d|. Their at-least-one-internal indicator is (3+S+T−ST)/4. Weight four transfer matrices M_j for signs 1,S,T,ST, with state order00,01,10,11:

```
M0 = [[1,0,1,2],[0,1,2,1],[0,3,0,1],[3,0,1,0]]
M1 = [[1,0,1,2],[0,-1,-2,-1],[0,-3,0,-1],[-3,0,-1,0]]
M2 = [[-1,0,-1,-2],[0,1,2,1],[0,-3,0,-1],[-3,0,-1,0]]
M3 = [[-1,0,-1,-2],[0,-1,-2,-1],[0,3,0,1],[3,0,1,0]]
```

Each eligible oriented child has two d solutions, so divide the trace sum by two in addition to the indicator's four. Therefore

q_P(2) = [3 tr(M0^P)+tr(M1^P)+tr(M2^P)−tr(M3^P)] / [8(4^P+(-2)^P)].

Their characteristic polynomials are respectively
(t−4)(t−2)(t+2)^2;
(t−2)(t^3+2t^2+2t+16) twice;
(t^2+8)(t^2+2t+4).
The cubic has one real root in (−3.1,−3) and its complex pair has modulus<sqrt(16/3), as follows from its positive derivative and root product. M3's root moduli are ≤sqrt8. Hence q_P(2)=3/8+O((3.1/4)^P), uniformly as P→∞. This is an exact finite transfer result; even extremely large P does not require sampling to get these two levels.

Independent dynamic programming on all initial pairs, P1…11, matches both formulas. In particular at P8 oriented survival numerator 25736 out of65792, at P10 422144 out of1049600, at P11 1515856 out of4192256. [Replay source](https://github.com/eliottcassidy2000/math/blob/9639d4002956cb94e1e76f9a32240705b79afdb2/research/euclid-crypto090-rule30-ambient-survival.cpp) also computes h3…8. Later h retain genuine finite-width dependencies and non-entrance components.

## Comparison to actual long paths, not conflation
Under the independent critical 0-or-2 Galton-Watson model, the survival probability is p_0=1, p_(h+1)=p_h−p_h^2/2, so p_h~2/h (reciprocal increments tend to1/2). Along a size-biased continued spine, sibling subtrees in that model are independent ordinary trees. For a path of length D, the expected H-clipped receipt size is (D−H)p_H+sum_{h=0}^{H−1}p_h, when H≤D.

Using actual task436 length308896 from [087](https://github.com/eliottcassidy2000/math/commit/b37f59228462c1820f705e6990c0da4bc9445f87), exact data and this reference:

|H| actual code bits | independent baseline expected |
|---:|---:|---:|
|1|154423|154448.5|
|2|115640|115836.75|
|4|77068|79779.80|
|8|49049|50522.74|
|16|28919|29737.00|
|32|16180|16532.89|
|64|8660|8829.05|
|128|4537|4593.41|
|256|2341|2353.15|
|512|1177|1196.50|

At h4 the discrepancy is about 11 baseline standard deviations if one incorrectly models the deterministic sampled spine as independent. These quantities show why the critical model gives a useful scale, but **cannot be used as a certified survival bound** for the named physical root. The ambient uniform first/second-layer theorem is mathematically exact; the sampled spine has a different distribution and potentially dependent residuals.

## Archive and peer
* [Fair characteristic geometric runs with infinite memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-fair-characteristic-geometric-runs-infinite-memory.md): even exact geometric tails do not imply finite-order Markov behavior. Our two exact ambient levels likewise do not justify independent offspring.
* [Inverse-collar reset grammar](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-inverse-collar-reset-grammar.md) uses a finite transition automaton retaining necessary boundary labels. Here the four-state transfer keeps the ordered two-column mark.
* [Six-clock run obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-six-clock-splits-and-periodic-run-obstruction.md) certifies actual run-start bounds by named finite phases; these ambient probabilities cannot substitute for the physical entrance phase.
* Peer tournament giant-token and extreme-statistics change at a second critical weight motivates checking the survival-tail law separately from mean offspring. Peer named rank-density capacity likewise encourages an exact local census before claiming concentration.

Five unfinished actual root trunks continue. Next 091.
