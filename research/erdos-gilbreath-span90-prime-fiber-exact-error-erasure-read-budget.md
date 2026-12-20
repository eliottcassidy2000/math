# Exact noisy read cost on the span-90 prime fiber

[Lagrange's four actual consecutive-prime windows](https://github.com/eliottcassidy2000/math/blob/bdc34575e61fbd0190225e5250db711cf7168608/research/lagrange-gilbreath-four-masks-one-actual-key-global-span90.md) attain [the span-90 lower bound](https://github.com/eliottcassidy2000/math/blob/49c6f3222eab5c5ab69ab4e644e546642b4dfbc4/research/erdos-gilbreath-four-mask-sharp-admissible-span90.md). The trial-division and ledger verification independently replayed. With the common key and exact apex 1 given, restrict the unknown window to those four witnesses. Its second-carry mask is a member of the binary odd-weight coset C={001,010,100,111}.

For at most e incorrect answers and s flagged erasures, with repeated raw reads allowed, the exact worst-case budgets for recovering the mask are
```text
fixed:    ceil(3(2e+s+1)/2)
adaptive: 3e+s+2.
```
The model reads named mask coordinates (or their XORs). This is an exact recovery budget on an actual-prime interior fiber, not a bound for determining the leading 1.

## Fixed bank

Every pair differs on two coordinates, and every two-coordinate difference occurs. If the coordinate counts are a,b,c, the three distances are a+b,a+c,b+c; the minimum must reach d=2e+s+1. Otherwise one can erase up to s disagreements and split the remaining disagreements into at most e incorrect replies on each word, making an identical report. Conversely distance at least d prohibits that ambiguity. Sum the three inequalities to get at least ceil(3d/2) reads. Balanced counts (k,k,k) for d=2k and (k,k+1,k+1) for d=2k+1 meet all three. A nonconstant XOR on C is just a coordinate or its complement, since all three coordinates sum to 1; constant XORs cannot help.

## Adaptive bank

For s=0 the fixed optimum already gives 3e+2; for flagged erasures repeat any erased read until it supplies an answer. For the lower bound, first erase the first s questions. With three of the four possible masks kept as candidates, answer with the majority predicted reply of the three as long as all three survive. This spends at most one unit of their total remaining error allowance per nonerased question. Once the first candidate dies at step j, the other two retain total allowance at least 3e+1−j (the eliminated allowance crossed from 0 to −1). For two remaining candidates with allowances a and b, an adversary can keep both for a+b further questions: an agreeing query costs nothing; a distinguishing query can spend a unit from whichever still has a positive allowance. At least a+b+1 further questions are necessary. This yields j+a+b+1>=3e+2, and the wasted s erased reads give the stated total. The majority lower bound even permits arbitrary binary queries about the four states.
