# Exact global adaptive erasure budget for disjoint variable-width incidence rails

Extends [Euler's one-erasure three-register theorem](https://github.com/eliottcassidy2000/math/blob/44cc0e603df47e8d9413d05746232b0e0624e095/research/euler-a000568-sharp-adaptive-one-erasure-incidence.md) and [Kaczynski's exact two-erasure Jordan budget](https://github.com/eliottcassidy2000/math/blob/c92d7363b1479d27986d5069ad86e79b0e2222c5/research/a000568-adaptive-one-lie-jordan-incidence-optimal.md). The result prices several independent read banks sharing a **single** erasure budget, rather than charging the worst case separately to each.

For rails i=1,...,h let n_i≥1 unknown independently readable registers, width w_i≥1. Each physical query a=1,...,n_i+w_i-1 on rail i returns every register in [a-w_i+1,a]∩[1,n_i] truthfully, or a flagged erasure. No physical query may be repeated, no query touches two different rails, and a register never successfully read can be changed without affecting answers (an independently changeable baseline also suffices for the lower bound). The adversary can choose at most E erasures online. Define

    m_i=ceil(n_i/w_i), delta_i=w_i m_i-n_i,
    c_i=delta_i+1.
    K(E)=max{#I : sum_{i in I} c_i≤E}.

If E≥min_i w_i, recovery is impossible. Otherwise the exact worst-case number of fresh attempts is

    E + sum_i m_i + K(E).

Here K(E) is computed by sorting the c_i and taking the longest affordable prefix. For a single rail this equals E+ceil((n+E)/w), including w=3,E=1,2. For independent Jordan incidence rails one may use w_i=3 if the distinct named observable really returns the three registers in that rail and no query mixes the rails. The present theorem does not assert a wider incidence formula for Jordan blocks or that literal Jordan observables provide arbitrarily many independent rails.

## Upper bound: one local slack counter per rail

Process one rail at a time. At first unread position j, try end a=j+w−1 and after each erased reply move the end one position backward until a success. With s successive erasures at this stage a success advances w−s registers, unless the remaining suffix is shorter. Endpoints cannot hit an old attempted query: if an earlier stage used t erasures, the next j is at least that earlier j+w−t, and even moving back s times its next endpoint is at least earlier j+2w−1−t−s > earlier j+w−1 since t+s≤E≤w−1. In a completed rail let E_i be the number of erasures actually used. The number of successes is at most ceil((n_i+E_i)/w_i), since each failed reply loses at most one slot from the full advance and only the last success may overhang. The number of attempted reads is therefore at most

    sum_i (E_i+m_i+1[E_i≥c_i]).

The inequality E_i<w_i ensures at most one extra success per rail. The set of rails incurring the surcharge has aggregate c_i cost≤sum_i E_i≤E, so there are at most K(E) of them. This proves the coupled upper bound without knowing the allocation of erased replies in advance.

## Lower bound: spend erasures on the compulsory first-window bank

A full cover of rail i by m_i successful queries has only delta_i wasted slots relative to w_i m_i. It must cover position 1 by some query with 1≤a≤w_i. Any such query with a<w_i−delta_i loses more than delta_i slots to the left boundary all by itself, impossible in an m_i-cover. Hence every m_i-cover must include a physical query from

    J_i={w_i−delta_i,...,w_i},  |J_i|=c_i.

Select K(E) rails with cheapest c_i and reserve the erasure set equal to the union of their J_i. Its size is ≤E. On a truthful baseline, erase every attempted query in this selected union. Any successful reconstruction then needs at least S=sum_i m_i+K(E) successful queries: targeted rails cannot use their m_i-cover at all, and other rails still need at least m_i. In a hypothetical total budget S+E−1, run this adversary until S−1 successes; if that threshold is reached, erase every further query. Exactly E−f attempts remain if f erasures have already occurred, so the total erasure allowance is respected. The strategy cannot terminate correctly before that threshold: an unread register can be changed while preserving all delivered answers. Nor can it terminate after it, since all further replies are erased. This proves the lower bound even for adaptive strategies and with the data values used to choose later queries. If E≥w_i, erase all w_i possible readers containing position 1 in that rail; its register is never observed, proving impossibility.

## Examples and replay

Two rails of length 3, width 3 have c_i=1 each. The budgets for E=0,1,2 are 2,4,6, not twice the isolated one-erasure budget in the E=1 case. Rails of lengths 5,6,7 at width 3 have slack costs 2,1,3 and baseline 7; with E=2 the exact budget is 10 (only one surcharge affordable), whereas applying independent worst-case two-erasure prices to all rails would give 5+5+5=15. The no-reread condition is essential: if repeat reads were allowed, erasures would no longer consume the compulsory physical first-window bank.

Exhaustive minimax replay used state (successful coverage mask, attempted-query mask, remaining erasures), recurring over every fresh query that adds an uncovered register, with worst branch between successful cover and erasure. Tested 526 two-rail cases with n_i=1..5, w_i=2..4, E<min w_i, total physical query count at most 13. Every result matches; maximum memo state count 82,739. Here is full pseudocode for independently reproducing the experiment:

    F(covered,attempted,e)=0 if covered=full
    otherwise min over fresh a touching an uncovered register:
       1+max(F(covered∪window(a),attempted∪{a},e),
             F(covered,attempted∪{a},e−1) if e>0).
    An empty minimization is infinity.

## Three archive transfers

- [Weighted pinned-tree layer knapsack](https://github.com/eliottcassidy2000/math/commit/d8c2460f9926281d8194b60ce3627279916d0b7d): clearing each charged cut has a fixed local activation cost, giving the global knapsack. Here each extra read is worth exactly one, so the otherwise difficult allocation collapses to cheapest-first sorting.
- [Fixed-tag square-zero packing slope](https://github.com/eliottcassidy2000/math/commit/681606ea95e39e7320af171c3466c111d6cf9d1b): cardinality alone misses an exact forbidden-gap tax. Here the first-window bank identifies the precise finite slack whose destruction forces the extra read.
- [Randomized sunflower erasure law](https://github.com/eliottcassidy2000/math/commit/4f1fcbb6695119f997386693b12f4373eb83b46b): distinguishes fixed-before-randomness erasures from an online adversary. Our exact budget uses the latter and makes no claim about expected randomized cost against an oblivious erasure set.

This is a certified disjoint-bank information-budget theorem, not a full formula for unmarked A000568, an arbitrary nonlinear decoder, or a proof of a prime conjecture. A natural next test is whether existing multi-window Jordan or Gilbreath banks possess the independence needed to apply the formula without overcounting shared reads.
