# Rule 30 rim erasures and circular Nim

The retained rim words are labeled cyclic binary words with at least one zero in which every run of ones has length 0 or 2 modulo 3. Reading from one zero to the next includes empty runs. The recent component census supplies a conserved integer $d=Σ_i⌈r_i/3⌉$ and an independently measurable phase $R$, the number of runs of length 2 modulo 3. Put $E=n-3d$. Then $3d=\#1+R$ and $E=\#0-R$ is the number of runs of length 0 modulo 3. A retained single-bit flip preserves $d$. We orient those physical flips and specify when several may be taken in one turn. All games below use normal play. [Dimer components](../kaczynski_rule30_rim_nonsync_dimer_components_20261211.md) · [component and sheet census](../kaczynski_rule30_rim_dimer_component_exact_census_20261211.md)

## Single erasures

**PROVED.** With only retained one-to-zero flips the nimber is $(\#1-2d)\bmod 2$. Each move reduces the excess $\#1-2d$ by one. Any positive run of length $3a$ can lose an endpoint. A run of length $3a-1≥5$ can lose its third bit, leaving a dimer and a shorter allowed run. The terminals therefore consist of $d$ isolated dimers, including the all-zero terminal when $d=0$. Induction on the excess proves the formula.

With only retained zero-to-one flips, the nimber is $R\bmod 2$ for $E>0$ and $(R-1)\bmod 2$ for $E=0$. A flip merges two neighboring runs and is legal precisely when at least one has length 2 modulo 3 and the word retains a zero. It reduces $R$ by one. For $E>0$ one can continue until $R=0$. For $E=0$ one must leave the final zero and can continue until $R=1$.

## Erasing an interval of ones has only four local nimbers

**PROVED.** Choose a nonempty contiguous interval contained in one run of ones. Change its bits to zeros in one turn provided there is an ordering of those erasures through retained words. Separate initial runs play independently because a zero cannot turn back into a one. The nimber of the entire word is the XOR of the following run values.

| Allowed run | Run nimber |
|---|---:|
| Empty | 0 |
| $3d-1$, $d≥1$ | $(d-1)\bmod 2$ |
| 3 | 1 |
| $3d$, $d≥2$ | $2+(d\bmod 2)$ |

For the proof, a deletion of $s$ consecutive ones introduces $s-1$ empty interior runs. Conservation of $E$ permits at most one such run, hence $s≤2$. If two consecutive bits are erased, the original run has type 0 modulo 3, and the two remnants have type 2 modulo 3. Conversely this split is legal by first erasing the left selected bit, then the right. A one-bit split of a type-0 run gives types 0 and 2, and a one-bit split of a type-2 run gives two type-2 remnants.

Let $A_d$ and $B_d$ be the values for lengths $3d$ and $3d-1$. A type-2 run splits into $B_i,B_j$ with $i+j=d$, $i,j≥1$. Thus $B_1=0$ and for $d≥2$ every option has value $d\bmod2$ by induction, proving the stated $B_d$. A type-0 run has one-bit options $A_i⊕B_{d-i}$ for $0≤i<d$ and two-bit options $B_i⊕B_{d-i}$ for $1≤i<d$. The latter supply $d\bmod2$ for $d≥2$. The former with $i=0,1$ supply $(d-1)\bmod2$ when defined. For $i≥2$ they supply only $2+((d-1)\bmod2)$. The least excluded value gives $A_0=0,A_1=1,A_2=2$ and then the displayed formula. Every split used in the recurrence fits in the specified run with the indicated erasure.

If instead one permits any nonempty ordered sequence of retained erasures anywhere inside the *single run chosen at the start of the turn*, its exact heap value is $r-2⌈r/3⌉$. After $s>0$ erasures the sum of the child excesses has fallen by $s$, so the XOR of their already determined values is strictly below the original excess. To attain every smaller value, first remove an endpoint from a positive run of type 0, if needed, then repeatedly split off one terminal dimer by erasing the third bit of the remaining long run. At each stage all residual excess lies in one run. Stop at the desired value. Length 12 already distinguishes these two move rules, with values 2 and 4 respectively.

## Merging an arc of runs gives circular Nim

**PROVED.** In the reverse direction a move chooses two or more consecutive runs and fills all the zeros *between* them, merging them into one run. The circle must retain a zero, and all these changes must be possible as retained zero-to-one flips within the chosen arc. A move may also choose all runs in cyclic order while leaving their last circular boundary in place.

Mark the $E$ type-0 runs in their cyclic order. For $E>0$ put one pile in each gap between consecutive marks, containing as many tokens as there are intervening type-2 runs. For $E=1$ there is a single cyclic gap. The complete attainable moves on this pile vector are precisely the moves that remove any positive total number of tokens from one or two adjacent piles, with any allocation that the piles allow. Thus for $E≥2$ the quotient is circular Nim $CN(E,2)$; for $E=1$ it is one ordinary heap. The terminal predicate and every normal-play Grundy value are preserved. The sizes of individual runs and the absolute location of the first mark have been forgotten. [Dufour and Heubach, *Circular Nim Games*](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v20i2p22)

A legal merge can involve at most one mark, since it replaces its entire arc by one run and preserves the total number of marks. A merge with no mark stays inside one pile and reduces it. A merge with one mark reduces its left and right neighboring piles, and preserves the mark in the merged run. For the converse choose a mark and the desired numbers of immediately adjacent type-2 runs on each side. Merge toward the mark successively. Each step merges one type-2 run with the surviving type-0 run and is legal. If $E=1$, use a single side to avoid counting the same run twice. This also proves the result when the word has rotational symmetry, by working with any cyclic indexing of its marks. For $E=0$ all runs have type 2. Any number from one to $R-1$ of the intervening zeros can be filled, giving one heap of size $R-1$.

The physical consequences for the first nonsaturated sectors are explicit.

| Surplus $E$ | Outcome on the run piles |
|---:|---|
| 1 or 2 | The nimber is the total $R$. Any smaller total is reachable in one move. |
| 3 | Losing exactly when the three sizes are equal. Otherwise reduce all larger piles to the minimum in one move. |
| 4 | Losing exactly when each opposite pair agrees. Otherwise reduce the larger member of each unequal opposite pair to its partner. The two selected piles, if both needed, are adjacent. |

From the displayed losing patterns, every legal move breaks at least one equality. The move equivalence explains how the established circular-Nim classifications enter the rim problem. The moves act on static forcing words in the retained flip graph. Which words occur along the backward single-seed Rule 30 orbit remains a separate question.

## The four-surplus sector at circumference 19

**PROVED.** For $E=4$, the fraction of losing labeled words in the entire $d$ component is
$$
             \frac{6}{(d+2)(d+3)}.
$$
The numerator count is $(n/4)(d+1)2^d$ at $n=3d+4$. Thus at circumference 19 and $d=5$, exactly **912 of 8,512** words lose the arc-merge game, a fraction of **3/28**. Every losing word in this sector has even $R$, since its pile vector is $(a,b,a,b)$.

To count the underlying words, root at a type-0 run. For a given ordered pile vector with sum $R$, there are $E+R$ runs in order. Give each marked run length $3u$ and each unmarked run length $3u+2$, with $u≥0$. The sum of the $u$'s is $d-R$. For each ordered tuple of these run lengths there are $n$ choices for the labeled position of the zero just before the root run. Divide by $E$ to unroot. This formula retains periodic words with their correct multiplicity, since every labeled word has exactly $E$ marked runs. In the variable $x$ marking $d$, the contribution of this ordered pile vector before the common factor $n/E$ is $x^R/(1-x)^{E+R}$.

For $E=4$ and pile vector $(a,b,a,b)$ write $s=a+b$. There are $s+1$ choices, and the generating function for losing rooted data is
$$
   \frac{1}{(1-x)^4}
   \sum_{s≥0}(s+1)\left(\frac{x}{1-x}\right)^{2s}
      =\frac1{(1-2x)^2}.
$$
All ordered pile vectors together have generating function $(1-2x)^{-4}$ by summing the four independent pile heights. Their coefficient ratio gives the formula. At $d=5$ the coefficients are $6·2^5$ and $\binom83·2^5=56·2^5$; multiplication by $19/4$ gives the physical counts above.

More generally for $E=2q≥4$, equal antipodal piles are sufficient for a loss. Any move on one or two neighboring piles has a disjoint antipodal copy which restores equality. The generating function for these marked data is $(1-2x)^{-q}$ by choosing the $q$ repeated pile sizes as above. Hence at least
$$
   \frac{n}{2q}\binom{d+q-1}{q-1}2^d
$$
labeled words lose in that sector. Equality for four piles follows from the explicit repair move. This statement supplies a lower bound at larger even surplus.

The replay enumerates labeled words, tests the interval condition using actual retained one-bit paths, computes mex on the resulting word game, and compares physical zero-merge options with the projected circular-pile options:

```sh
python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_rim.py
```
