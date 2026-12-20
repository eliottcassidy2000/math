# Sharp dense-to-sparse two-gap transition at the full Gilbreath apex

Combine [Gauss's odd penultimate row](./gauss-gilbreath-two-gap-bands-one-row-below-apex.md), [Weil's even apex](./weil-gilbreath-two-gap-bands-at-the-even-apex.md), and [Gauss's improved threshold](./gauss-gilbreath-even-apex-two-gap-small-threshold.md). The sufficient threshold 2,345,741 is in fact sharp. More broadly, the *entire range below that threshold* is one parity interval (no band decomposition needed), at both depths 4,692,519 and 4,692,520.

Freeze the prime half-gap ancestry through 80,420,113 as in those notes. Let B_i be its right-ending diagonal. Use the established ledger
- max B_i=6; B_i∈{0,1} for i≥174;
- m=4,692,518, sum_{i<m} B_i = S=2,345,738, and B_m=0.

For arbitrary positive synthetic penultimate half-gap u put C_0=u and C_{i+1}=|C_i−B_i|. At an apex with r reverse steps, the admissible final half-gaps v are obtained by reversing from {1} through the centers C_{r-1},...,C_0.

**Theorem.** For every integer 1≤u≤S+2 the entire nonnegative inverse fiber is the parity interval
[
 \{v: 0\le v\le R,\ v\equiv R\pmod2\},\qquad R=1+\sum_{i=0}^{r-1}C_i,
]
at r=m+1 and r=m+2. Discard zero for a positive half-gap. The number of positive v is therefore floor((R+1)/2). This family concerns synthetic terminal gaps, not consecutive-prime realizability.

## Proof: one mixed bit and a monotone radius

If the current inverse fiber is the full nonnegative parity interval of radius H and the next center is C≥0, then the reverse update produces the union C±y restricted to nonnegative values. Its two parities coincide; the plus branch starts at C or C+1 and the minus branch ends at C or C−1. Therefore the union is a full nonnegative parity interval with new radius H+C whenever C≤H+1. This is the exact closure test; it involves only the marked center and current radius.

At entry into the binary tail, C_174≤u−L if u≥L=sum_{j<174} B_j (in fact equality), and C_174≤max(u,6)≤1044+6 if u<L. In the first case, the remaining count of ones is S−L; until C hits zero it decreases by one at each such slot, then alternates between zero and one at later one slots. In the second case the remaining count of ones greatly exceeds 1044+6. Since u≤S+2, the final center is at most two in both cases, including the extra B_m=0.

Thus the reverse pass begins with H=1 and C≤2. In the binary tail each successive center increases by at most one. Since H_new=H+C≥C, the next center is at most H_new+1. This propagates dense parity intervals through the whole tail.

At entry into the old finite collar there is already enormous spare radius: each one slot in the tail implies at least one of its endpoint centers is ≥1, hence the tail center sum is at least half the tail number of one slots. In particular the radius before processing C_174 already exceeds 5. After processing any center C, the radius is at least C+5; the next center increases by at most six, so it satisfies the same closure inequality. The condition then inducts through all 174 collar rows. This proves the universal dense regime.

For u≥S+3 the cited alternating suffix theorems give a fixed count independent of u. Thus the threshold is sharp: immediately before it the inverse is a full parity interval with nearly twice as many solutions, and after it the sparse band law takes over. No extrapolation from a finite sample is used.

## Exact transition counts from the earlier weighted ledgers

For u≥S, C_i=u−S_i where S_i=sum_{j<i} B_j. The odd-weight ledger from Gauss gives W_o=sum_{j odd}(j+1)B_j/2=1376359456027. The even weighted ledger from Weil gives W_e=sum_{j even}jB_j/2=1375046118358; subtract the unweighted contribution 4,692,520 from the high-band count. Also sum_{j odd}B_j=1,173,053. Hence
[
\sum_{j<m}j B_j=2(W_o+W_e)-1173053=5502809975717,
\qquad \sum_{i=0}^m S_i=mS-\sum_{j<m}jB_j=5504607812567.
]
The even apex adds one further center u−S, since B_m=0.

| u | Odd radius | Odd positive count | Even radius | Even positive count |
|---:|---:|---:|---:|---:|
|2345738|5502812321456|2751406160728|5502812321456|2751406160728|
|2345739|5502817013975|2751408506988|5502817013976|2751408506988|
|2345740|5502821706494|2751410853247|5502821706496|2751410853248|
|2345741 and larger|sparse bands|1376364148547|sparse bands|1375051397221|

For u=S+2 the odd and even radii are even: every positive even v up to the indicated radius works. At u=S+3 the sharp count falls discontinuously by roughly one half. This gives an exact finite-height phase boundary rather than merely a sufficient large-gap approximation.

## Transfer

- The marked Ferrers staircase boundary is now the integer inequality C≤H+1. It distinguishes first contact from eventual intersection, and the large binary tail creates a reserve before the finite nonbinary collar.
- Rule 90 supplies the old binary diagonal, but the *integer radius* is the extra register that validates the nonlinear reverse fold. This is the same structural distinction as the K4 XOR mark versus a signed crossing count.
- The two reciprocal Collatz rails likewise contain parity branches where a small affine correction controls a sharp height fence. Here that correction is exactly one; no claim is made that the analogous Collatz separation follows.

The theorem is stronger than the previous large-gap counts in its stated finite setting. The missing move toward prime Gilbreath is to carry a comparable closure rule across actual varying prime ancestries and endpoint constraints.
