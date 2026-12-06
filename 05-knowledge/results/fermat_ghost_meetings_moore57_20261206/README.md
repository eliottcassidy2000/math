# Why 5 and 17 recur: signed Fermat meetings and the unique Moore pair

Let S_±(x)=oddpart(3x±1) for positive odd x. The minus map is the magnitude readout of ordinary Collatz on negative integers. The three [known odd cycles](https://web.williams.edu/Mathematics/sjmiller/public_html/1/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf) have minima 1,5,17. Their completeness is conjectural. The five known Fermat primes are likewise not a proven complete list. The exact statements below are intersections with structural tests, not new completeness claims.

## 1. A signed coalescence at each adjacent Fermat rung

For any positive odd b and any positive integer A,
    S_-^A(1+b·2^A) = S_+^A(1+b·2^(2A)) = oddpart(b·3^A+1).
For the first A−1 steps the minus valuations are one and the plus valuations two. Both have fixed offset 1 on their respective affine branches. Just before the last step the two states are 1+2b·3^(A−1) and 1+4b·3^(A−1); the unhalved outputs are 2(b·3^A+1) and 4(b·3^A+1). Therefore removing all powers of two leaves the same integer. This combines the inherited [positive Fermat run](../../../01-canon/theorems/THM-4793-the-fermat-line-under-collatz-valuation-two-descent-exact-merge-of-consecutive-lines-and-pepin-as-an-affine-cycle-type.md) with a negative-sheet run. The two axes **meet at this state**, not after every subsequent step, since the rules still have different signs.

For b=1 let C(A)=oddpart(3^A+1). It is (3^A+1)/2 for A even, (3^A+1)/4 for A odd, by the last three binary digits of 3^A. The first outputs are:
    A=1,2,3,4,5  →  C(A)=1,5,7,41,61.
These are all in the three known minus cycles. At every A≥6 the lower bound (3^A+1)/4 exceeds 91, the largest site in those cycles. **Exactly five exponents hit the known skeleton at this marked meeting**, and exactly three of those exponents are powers of two. For neighboring Fermat starts F_j on minus and F_(j+1) on plus, take A=2^j. Thus the only nontrivial ghost representatives selected at the meeting are **5 and 17** (the meeting for 17 is at its cycle site 41). This classifies hits on the specified skeleton, not all future descents and not all ghost cycles.

The first nontrivial Fermat rung gives a particularly tight fact: the first minus exit lands on its own starting value iff j=1. For A even, the equality reduces to 3^A=2^(A+1)+1; factoring (3^(A/2)−1)(3^(A/2)+1) forces the two consecutive evens 2,4, hence A=2. The remaining Fermat boundary A=1 falls to 1. At j=2 the first exit is 41; two more valuation-one steps and a valuation-four step reach 17 exactly. These are checkable return mechanisms, not numerical labels imposed on the cycles after the fact.

For a putative minus cycle with minimum F_j, j≥2, the odd period is at least 2^j+j+1. At the first meeting, C(2^j)−1=(3^(2^j)−1)/2 has valuation j+1, so the next j steps again have valuation one and are strictly increasing. No return has occurred by then. The bound is sharp at j=2 (period 7), but does not give an upper bound. For the **known** later primes F_3=257 and F_4=65537 the replay certifies first strict retreats at odd steps 23 and 39, to 175 and 28795, respectively. Neither is a cycle minimum. F_0=3 retreats to 1 in one step. Hence among the five known Fermat primes precisely 5 and 17 are minus cycle minima. An unknown prime at a later rung would not be covered by that finite check.

## 2. The same meeting provides a shifted prime detector, not a prime cutoff

Put N_k=C(2^k)=(3^(2^k)+1)/2 for k≥1. These integers are pairwise coprime: modulo N_i, 3^(2^i)=−1, and squaring before any later rung gives +1; division by two is harmless. For a prime F_j with j≥1, 3 is primitive modulo F_j, so F_j divides N_k iff k=2^j−1. Indeed the halfway power of the primitive root is −1. Conversely divisibility F_j|N_(2^j−1) is precisely [Pépin's test](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf) and forces F_j prime. Thus the **prime detector is an off-diagonal divisibility relation between a starting rung and a synchronized exit**, not the fact that a signed orbit meets or closes.

At 5 the off-diagonal collapses to the same index k=1 and its exit is precisely 5. At 17 the primality-reading exit is the next crossing k=3, which gives 3281=17·193, whereas its own signed meeting k=2 is 41. The prior [ghost-return clocks on Fermat fields](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md) provide a complementary test of guarded words: after the −17 cycle, the residue multiplier for every Fermat prime j≥2 generates the full nonzero slope rail, but the itinerary and integer return must still be checked independently. Neither residue result bounds the index of future Fermat primes.

## 3. The exact Moore intersection actually singles out 5↔7

From the [diameter-two spectrum](../moore_degree_condensation_fermat_voltage_20261206/README.md) a possible nondegenerate branching degree is d=(t²+3)/4, with t odd, t>1 and t|15. Independent of the divisibility restriction, impose an actual minus edge t→d. If the odd-step valuation is a=1, the condition is
    t²−6t+5=(t−1)(t−5)=0.
If a≥2, the output cannot be d because t²+3>3t−1 for all real t. In the reverse direction d→t forces t | 5 by clearing the denominator in 3d−1=(3t²+5)/4. Hence the **only nondegenerate edge either way** between those two Moore coordinates is the pair (t,d)=(5,7), and it works both ways with valuations 1,2. This selects Hoffman–Singleton, not Petersen or the putative degree-57 graph, and does not even require deciding existence at degree 57. As a check on the finite candidate list, the other gap labels t=3,15 drain to 1. Separately, the only diameter-two Moore graph whose *order* is a Fermat number is C5; order and spectral gap are different comparisons.

## 4. Structural principle and what would make a global proof

There are three different ways a finite count became exact:
* **Real inequality:** a signed exit moves beyond every site of the fixed known skeleton after A=5. This exhausts a finite **intersection**, not the dynamical system.
* **Arithmetic guard:** prime iff a particular half-turn divides the shifted exit. This is an exact membership predicate, but the testing index is unbounded.
* **Spectral rigidity:** unique radius-two routes force a quadratic trace identity; its integer multiplicities force t|15. The minus-edge intersection then reduces to a factored quadratic. Spectral feasibility of degree 57 is not construction.

The useful unifying question is whether a hypothetical new ghost cycle or a later prime would force a **bounded order-independent integer defect** of this kind. A shared residue, a finite graph that permits every rung, or a long forced ascent cannot supply it: no one of them bounds where the next witness can live. The exact signed meetings and the unique Moore pair are concrete test cases for a stronger return principle, not a claim that the two open lists are complete.

Run node replay.js for the two signed word computations, the known-prime retreats, the Pépin controls and the Moore edge checks.
