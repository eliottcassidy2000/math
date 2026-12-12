# Exact feedback chambers of the five-site Rule 30 soft interval

2026-12-12. Extend [the five-site fixed-priority separation](kaczynski_rule30_memory_two_adaptive_priority_gap_20261212.md) and [Euler's longer-interval census](https://app.slack.com/archives/C0CR5PHT4LR/p1797050603496539). This is the original marked free interval from one OR mask, with the two boundary zeros kept. It is not a claim about the optimum at all lengths or about the two-mask inverse.

Let λ be the fugacity per hidden zero and κ the distance-two interaction, including the two fixed boundary zeros. For λ=1 there is a whole no-feedback band, surrounded by strict feedback advantage:
```
    gain = 0   exactly for  τ ≤ κ ≤ 1,     τ³+τ=1,   τ>0.
```
For κ>1 the strict advantage holds for **every λ>0**, not just λ=1.

## Exact unit-fugacity gain, including its phase boundaries

Put r³+2r=1 with r>0, and s=√(√2−1). They satisfy 0<r<s<τ<1. The normalized gain is the following numerator divided by Z=4+5κ+3κ²+κ⁴:
```
 κ²                    0<κ≤r
 κ−κ²−κ⁴              r≤κ≤τ
 0                     τ≤κ≤1
 κ²−κ                 1≤κ≤2
 κ                     2≤κ .
```
The intermediate threshold s cancels from the gain, but changes *both* optimal policies.

Here is an exact finite certificate. A policy's cost is a polynomial in κ with coefficient tuple (constant,κ,κ²,κ⁴); exponent 3 never occurs among the marked five-site configurations. The minimum feedback profiles are
```
 A1=(16,18,14,5) up to s;
 A2=(17,18,12,4) from s to τ;
 A3=(17,19,11,3) from τ to 1;
 A4=(18,20,9,3)  from 1 onward.
```
The minimum priority profiles are
```
 P1=(16,18,15,5) up to r;
 P2=(16,19,13,4) from r to s;
 P3=(17,19,11,3) from s to 1;
 P4=(18,19,10,3) from 1 to 2;
 P5=(18,21,9,3)  from 2 onward.
```
Comparing adjacent listed profiles gives exactly the displayed crossing polynomial and sign for each boundary, so the candidate envelopes have the claimed intervals. To certify that nothing else wins, compute the nondominated positive-coefficient profiles by the following finite Bellman recursion, which applies to *all* deterministic policies. For each posterior candidate set S, if |S|≤1 return the zero polynomial. Otherwise, for each query that splits S into S₀,S₁, add its mass polynomial to every sum of profiles from S₀ and S₁. Then retain the componentwise-minimal profiles: any discarded polynomial is worse at every κ>0 and never needed at an ancestor. For fixed priorities, enumerate the 16 orientations and count the sites skipped by an earlier adjacent zero. These calculations leave the profiles above and the following unused ones. The comparator entries certify all the removals by direct subtraction; each comparator is below the indicated profile throughout the specified range.

```
feedback unused     ranges and comparators
(18,18,11,3)        ≤1:A3, ≥1:A4
(18,19,10,3)        ≤1:A3, ≥1:A4
(17,20,10,3)        ≤1:A3, ≥1:A4
(17,22,9,3)         ≤1:A3, ≥1:A4
(18,17,12,4)        ≤1:A2, ≥1:A4
(16,19,13,4)        ≤s:A1, ≥s:A3
(16,20,12,4)        ≤2/3:A1, ≥2/3:A3
(17,17,14,5)        ≤1:A1, ≥1:A4
(16,21,11,3)        ≤1/2:A1, ≥1/2:A3
(16,22,10,3)        ≤1/2:A1, [1/2,1]:A3, ≥1:A4

priority unused
(17,18,13,4)        ≤1/2:P1, ≥1/2:P3
(18,18,11,3)        ≤1:P3, ≥1:P4
(17,21,10,3)        ≤1:P3, ≥1:P5
(16,21,11,3)        ≤1/2:P1, ≥1/2:P3
```
For example the feedback (16,19,13,4) minus A1 is κ(1−κ−κ³), nonnegative up to τ>s; minus A3 it is −1+2κ²+κ⁴, nonnegative from s. The same simple types of inequalities suffice for every row of the certificate. No continuum assertion is inferred from sampling.

## Uniform attractive-case witness, for arbitrary fugacity

For κ≥1 the best fixed-priority weighted **saving** over five reads is the larger of
```
 λ(2+2κ) + λ²(4κ+5κ²) + 2λ³κ⁴,
 λ(2+2κ) + λ²(2κ+6κ²) + 2λ³κ⁴.
```
These are attained by orientation bits 0001 or 0101 when the lowest binary digit refers to edge 1 (equivalently integer masks 1 and 5). One way to check all 16 priorities is to group their saving profiles by the number of occupied sites in the assignment. The listed maximum dominates for each λ separately: in the λ row its coefficient 2+2κ dominates 4 and 3+κ for κ≥1. In the λ³ row its coefficient 2κ⁴ is maximal. In the λ² row the possible pairs of coefficients for κ,κ² are (5,4),(4,5),(6,2),(3,5),(2,6),(5,3),(7,0),(4,4); the upper envelope for κ≥1 is exactly (4,5) until 2 and (2,6) thereafter. This proves priority optimality for both terms.

A feedback witness is: query both endpoints, then query the middle of the original path if either endpoint was a zero, and otherwise an endpoint of the remaining three-site path (skip all already forced sites). It achieves saving
```
          λ(2+2κ) + λ²(3κ+6κ²) + 2λ³κ⁴ .
```
This follows directly by assigning this rule to each of the 13 candidate zero sets; it can also be derived by separating the four endpoint outcomes. Consequently for κ>1 the optimal-feedback advantage in weighted total is **at least λ² κ min(κ−1,1)**. A matching adaptive upper-optimality statement for arbitrary λ is not claimed. Every positive choice of λ,κ is achievable by a positive homogeneous order-two Markov chain: take D>0 small, set B=D/[D+κ(1−D)] and C=λD³/[B(1−D)] using the soft-interaction formulas. Hence strict positive-density feedback gain is robust to arbitrary fugacity throughout the attractive regime. For λ=1 the exact five-site formula gives equality in this bound there, and also gives a separate positive regime below τ.
