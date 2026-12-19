# Under center alternation, every fixed column to the left reads the right mark tape

The [depth-four and depth-eight registers](https://github.com/eliottcassidy2000/math/blob/5fdd1040916a6772114e3b623d4b11885e81be23/research/rule30-alternating-center-left-registers-at-four-and-eight.md) are the first instances of an all-depth triangular readout. For each d≥1, **one phase at site −d recovers the sampled right neighbor after a finite initial block**. Consequently, for the public singleton, if the center eventually alternates then *every* left fixed column must be aperiodic, already on the indicated phase. This imposes a condition on the alternation scenario, not a contradiction of it.

## All-depth induction

Write A_d and B_d for site −d at the center-zero and center-one phases of a base sample j. Write s_i for site +1 at the center-zero phase of sample j+i. Let S denote shift s_i→s_(i+1). We have
```
A_0=0, B_0=1, A_1=1+s_0, B_1=1,
A_(d+1)=B_d + (A_d OR A_(d−1)),
B_(d+1)=S A_d + (B_d OR B_(d−1)).
```
Here + is XOR. These follow from the inverse rule, with no independence assumption on the marks.

For every k≥1, A_(2k) depends only on s_0,…,s_(k−1), whereas B_(2k)=s_k+F_k(s_0,…,s_(k−1)). For every k≥0, A_(2k+1)=s_k+G_k(s_0,…,s_(k−1)), whereas B_(2k+1) depends only on s_0,…,s_k.

The base odd depth one is immediate. Given the even-depth assertion and the preceding odd-depth A bound, A_(2k+1) inherits the unique highest variable s_k from B_(2k), and B_(2k+1) uses no variable beyond s_k. Conversely, given the odd-depth assertion and the previous even-depth bounds, S A_(2k+1) is the only term in B_(2k+2) involving s_(k+1), and A_(2k+2) uses no variable beyond s_k. This also covers the step from depth one to two (A_0,B_0 are constant). No adjacent-mark restriction is needed for the induction.

## Consequences for actual fixed columns

Fix d and take k=floor(d/2). The selected phase y_j at site −d is s_(j+k) plus a Boolean function of the previous k samples. Knowing the first k right samples, replay the recursion to recover the rest from y. If y has eventual period p, the last k samples and a phase mod p make a finite deterministic state: the mark word then has an eventual period at most p·2^k. Conversely a periodic mark tail yields periodic outputs because the window is finite. In the singleton case, [the expanding vacuum excludes any periodic mark tail under center alternation](https://github.com/eliottcassidy2000/math/blob/ac0dd6c6e31fa8c0f62af7a2e998e8af93693d43/research/rule30-alternating-center-all-periodic-gap-tails-excluded.md). Hence the selected phase at every left site is aperiodic.

More quantitatively for any input tape, if P_s(n) and P_y(n) count distinct length-n factors in the input and selected output, respectively,
```
P_y(n) ≤ P_s(n+k) ≤ 2^k P_y(n).
```
The first inequality is a local map; the second holds because a length-n output and its prefix of k input bits specify a unique length-(n+k) input. This gives the same factor entropy, even when the measure or density data differ across columns. A periodic whole-line driven example still passes the local identities; the singleton conclusion uses its vacuum.

## Depth 16 check

At site −16 the odd (center-one) value is
```
B_16 = s_8 + s_7 + s_6 + s_5 + s_2 s_4 + s_3 s_6 + s_4 s_6 + s_5 s_7 .
```
This simplification uses s_i s_(i+1)=0. It differs from a simple dyadic XOR stencil, but the new coordinate s_8 remains free with coefficient one. For verification, compute the recurrence in squarefree Boolean polynomials, discarding terms containing adjacent marks, and compare with the numerical left inverse through depth 24 on all 610 admissible 13-sample blocks. The resulting 29,280 phase values agree. The triangular induction proves the all-depth assertion without relying on that finite check.
