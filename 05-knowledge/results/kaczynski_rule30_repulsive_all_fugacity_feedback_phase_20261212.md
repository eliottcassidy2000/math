# An exact all-fugacity line for five-site repulsive feedback

2026-12-12. Combine [the unit-fugacity chamber table](kaczynski_rule30_five_site_feedback_chambers_20261212.md) and [Euler's exact attractive-sector optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797050761986079). For the **original five-site free interval** with its two marked boundary zeros, the complete strict-feedback criterion is
```
 κ>1: always;
 κ=1: never;
 0<κ<1: exactly when  λκ³ < 1−κ.
```
Here λ is the fugacity and κ the soft distance-two interaction, and the comparison is adaptive feedback versus a fixed literal priority with forced sites skipped. This is not a classification at larger interval lengths.

## A five-profile envelope on the repulsive side

Use weighted savings over five literal reads. The ordered coefficient tuple (a,b,c,d,e) denotes
```
        λ(a+bκ) + λ²(cκ+dκ²) + e λ³κ⁴ .
```
For 0<κ<1 the fixed optimum is the maximum of the four profiles A,C,E,D₀ below. The adaptive optimum is their maximum with B,D added:
```
 A  =(3,1,5,4,2)     E  =(4,0,4,4,2)
 C  =(4,0,6,2,1)     D₀ =(4,0,7,0,0)
 B  =(3,1,6,3,1)     D  =(4,0,7,1,0).
```
This gives the exact gain at all λ there, with no implicit optimization over decision trees remaining. The first-order part of a profile is the total saving on singleton zero sets, the second-order part is the pair saving, and the last coordinate is the unique triple saving. The baseline weighted mass for normalization is
```
       Z=1+λ(3+2κ)+λ²(3κ+3κ²)+λ³κ⁴.
```

**Finite certificate for the envelope.** Track the full six coefficients of weighted cost with monomials 1,λ,λκ,λ²κ,λ²κ²,λ³κ⁴. At a candidate set S, try every splitting coordinate and add the coefficient vector of its mass to each achievable sum from the two children; then discard componentwise dominated vectors. At a singleton the only cost vector is zero. This exact finite recursion on 13 candidates, followed by subtracting from 5 times the root mass, gives these undominated adaptive saving vectors:
```
 (3,1,5,4,2) (2,2,5,4,2) (2,2,4,5,2) (3,1,4,5,2)
 (3,1,2,6,2) (2,2,3,6,2) (3,1,6,3,1) (2,2,6,3,1)
 (4,0,6,2,1) (4,0,5,3,1) (4,0,7,1,0) (3,1,7,1,0)
 (4,0,4,4,2) (4,0,3,5,2).
```
For fixed priorities the distinct vectors from the 16 edge orientations are
```
 (3,1,5,4,2) (2,2,4,5,2) (3,1,6,2,1) (2,2,5,4,2)
 (3,1,3,5,2) (2,2,2,6,2) (3,1,5,3,1) (4,0,6,2,1)
 (4,0,7,0,0) (4,0,4,4,2).
```
For κ<1 compare coefficient groups at each power of λ, using 4>3+κ>2+2κ and the displayed linear/quadratic pairs in κ. This removes all vectors outside the stated envelope. For example A dominates (3,1,4,5,2) by κ−κ² in the λ² coefficient, and C dominates (4,0,5,3,1) by the same difference. All remaining comparisons can be made groupwise by the same rule. A reproducible recursion is:

```text
front(S):
    if size(S) <= 1: return {zero}
    C = {}
    for i with nonempty S0(i),S1(i):
        for v0 in front(S0(i)), v1 in front(S1(i)):
            add mass_vector(S)+v0+v1 to C
    return componentwise_minima(C)
```
Candidates are all subsets of [5] without adjacent vertices. Their weight exponents are their size and the number of distance-two pairs plus the number of selected endpoints. For fixed priorities, replace the recursion by the exact adjacency-skip count for each orientation as in the [fixed-priority theorem](kaczynski_rule30_memory_two_adaptive_priority_gap_20261212.md).

## One identity isolates the entire activation boundary

Write each letter also for its evaluated weighted saving, and set
```
             g=λ² κ(1−κ−λκ³).
```
Then B=A+g and D=C+g, identically. If g≤0 neither adaptive profile improves the fixed optimum. If g>0, D>C and D>D₀; also
```
           D−E=λ²κ[3(1−κ)−2λκ³]>0.
```
If D>A it beats every fixed profile, and if D≤A then A already dominates C,E,D₀ and B>A. This proves the strict criterion, including the equality case on the curve. More explicitly, in the positive region the normalized gain is
```
 [ max(A,C)+g − max(A,C,E,D₀) ] / Z .
```
Thus the apparent two-dimensional decision-tree problem reduces to a single activation curve plus four explicit priority profiles. At λ=1 it reproduces the root τ³+τ=1; at κ>1 use Euler's exact sector proof, giving weighted gain λ²κ min(κ−1,1). No extrapolation of the five-site activation curve to larger gaps is implied.
