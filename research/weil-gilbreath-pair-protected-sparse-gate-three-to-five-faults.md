# The first nontrivial fault plateau when every pair address is protected

In the [sparse Pascal gate model](https://github.com/eliottcassidy2000/math/blob/0a7b1e83d367ae8e0c6d71ccd752e1b220823442/research/cauchy-gilbreath-minimal-sparse-fault-rigidity.md), protect the boundary and **all** weight-two source addresses but no other addresses. On k≥4 Boolean coordinates, the minimum density of the truth table of Q=1+F and the corresponding synthetic loss rate (1+density)/3 are

| Budget (at most) | Minimum density | Loss rate |
|---:|---:|---:|
| 3 | 3/8 | 11/24 |
| 4 | 3/8 | 11/24 |
| 5 | 5/16 | 7/16 |

The exact fault sets attaining these levels are:
* Three flips: two singletons i,j and the triple {i,j,a}.
* Exactly four flips: two singletons i,j, the triple {i,j,a}, and one more address {i,j}∪V with V nonempty and disjoint from {i,j,a}. A four-budget optimum may instead use the three-flip set.
* Five flips: two singletons i,j and the three addresses {i,j,a},{i,j,b},{i,j,a,b}, where a,b are distinct and outside {i,j}.

So the five-flip extremizers number C(k,2)C(k−2,2). The four-flip count, excluding the three-flip optima, is C(k,2)[(k−2)(2^(k−3)−1)−C(k−2,2)]. At k=3 the three-flip result still holds, but there is no additional four-flip optimum and no five-flip pattern. These are exact counts of actual faults, not of tail choices.

## Density proof

Let S be the set of edited singleton coordinates, l=|S|, and let Q0=1+sum_(s∈S) t_s. Write T_A for a non-singleton monomial (degree ≥3). Relative to Q0, toggling on a monomial changes the density by the negative of its signed gain

    D_S(A) = E[(-1)^(sum_(s∈S) t_s) T_A]
           = (−1)^l 2^(−|A|) if S⊆A, else 0.

For XORs of monomials use the ordinary inclusion expansion. In particular two monomials give D(A)+D(B)−2D(A∪B) and three add the corresponding pair terms and +4D(A∪B∪C).

If l=0, the union of at most five monomial supports has density ≤5/8, leaving density ≥3/8 (and at the budgets 3,4 the bounds are stronger). If l=1, write F=t+F0+tF1, with F0,F1 independent of t. Conditioning on t shows gain ≤min(Pr(F0=1),Pr(F1=1))/2. With at most four high monomials, if u are in tF1 and v in F0 this is at most min(u/8,v/16)≤1/8. At budget four (u+v≤3), equality would require u=1,v=2, the degree of the lone F1 monomial to be two, and F0=1 throughout its support. Set every free coordinate outside that degree-two support's defining pair to zero; both F0 monomials have degree at least three and vanish, so equality is impossible. At budget three the bound is already strictly less. If l=3 each individual high gain is nonpositive, and any two-way gain is at most 2·2^−4 since the union of two distinct high addresses has size at least four. For l≥4 the at most one high monomial has gain at most 1/16, or there are no high monomials.

It remains to take l=2. One high monomial gives at most 1/8, with equality precisely for a triple containing both singles. For two high monomials, if either fails to contain S, the gain is strictly less than 1/8 (when exactly one contains S their union creates a strict subtraction). If both contain S the gain is one quarter of the XOR density of their nonempty extra supports. Two distinct positive monomials have XOR density at most 1/2: if neither is a singleton, their sum of densities is at most 1/2 and their intersection is positive; otherwise condition on the singleton coordinate. Equality requires that singleton to be absent from the other monomial. This proves the four-flip classification.

For three high monomials, if at least one but not all contain S, the pair terms involving one containing S already cancel the positive triple term. The gain is then at most that of the one or two containing S, hence ≤1/8. If none contain S but the triple union does, some pair union necessarily contains S. Its subtraction together with the triple term leaves gain at most 2·2^−4. If all contain S, the gain is one quarter of the XOR density of three positive monomials on the extra supports. That density is at most 3/4, with equality only for t_a,t_b,t_at_b: with no singleton the union bound is strict; with exactly one singleton, conditioning on it gives strictly less than 3/4 (equality would force a second singleton); with two singleton monomials the third must be their product by the signed gain formula; with three singleton monomials the XOR is balanced. This completes all cases.

Exact bitmask enumeration checks all sets through budget five at k=4,5 and through budget four at k=6. The exact four-flip optimum counts are 6,60,330 respectively; five-flip counts at k=4,5 are 6,30.

This uses the [local-update atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) to separate the Boolean weight from the integer loss rate, the [shared-witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) to keep pair and triple intersections instead of treating support sizes as independent, and [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) to distinguish the original protected addresses from their transformed truth-table support. No prime gate distribution is assumed.
