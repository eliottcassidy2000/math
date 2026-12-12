# Three interlaced stencils give an N²+1 small-rate sentinel bound

**Proved.** In the [infinitesimal-rate gap problem](https://github.com/eliottcassidy2000/math/commit/bb5aefe77318eec5bd26d395fe5e034d14b3fd5b), fix N≥2 and then take k>0 sufficiently small. The upper bound improves to h≤N²+1, further sharpening [Euler's consecutive-product stencil](https://app.slack.com/archives/C0CR5PHT4LR/p1797046969170849). At the lower Hahn boundary h=m(m+1)+1, m=floor(N/2), the *limiting shifted uniform grid* is feasible only for N=2,4,6. For all other N, h_min(N,k)≥m(m+1)+2 for sufficiently small k. Feasibility at k=0 is understood after size bias, not as the trivial zero-rate original law.

## 1. Combine three stencils without sharing any negative correction

Put d=N−1. For each q=0,1,2 use nodes
```
b_i^(q)=2+i(i+q),    i=0,...,d.
```
The stencils meet only at their first node 2: for i≥1, i², i(i+1), i(i+2) are distinct and all lie below (i+1)². Their largest node is 2+d(d+2)=N²+1. Let ℓ_i^(q) be the corresponding Lagrange coefficient for evaluating at the deleted point 1. Each stencil by itself transfers the unit mass at 1 exactly for polynomials of degree ≤d, although some individual corrections may exceed the available unit weight.

For i≥1 the barycentric product has the exact form
```
∏_(1≤j≤d,j≠i) j(j+q)/|i(i+q)−j(j+q)|
= [(2i+q)(i+q−1)!/(q! i!)] · [d!(d+q)!/((d−i)!(d+i+q)!)].
```
The second bracket is ≤1. The coefficient |ℓ_i^(q)(1)| is bounded by this product divided by i(i+q), times exp(∑_(j≥1,j≠i)1/[j(j+q)]). For q=0 the prefactor is 2/i²; for q=1 it is (2i+1)/(i(i+1)); for q=2 it is (i+1)²/(i(i+2)). The harmonic sums are π²/6, 1, and 3/4 respectively before excluding i. For q=0, separate i=1 from i≥2 to get an upper bound 3.82. Similarly for q=1 the bound is 2.48, and for q=2 it is 2.39 (at i=1 use (4/3)e^(5/12); at i≥2 use (9/8)e^(3/4)).

Use the three stencils with weights 1/4, 3/8, 3/8. Every coefficient at a nonshared node now has absolute correction strictly less than one; the three contributions at the shared node 2 are all positive. Thus the uniform weight at 1 is transferred to strictly positive weights on the remaining original grid, preserving every moment up to d. The target is interior, so [the exact size-biased equations](https://github.com/eliottcassidy2000/math/commit/bb5aefe77318eec5bd26d395fe5e034d14b3fd5b) continue to have positive solutions for all sufficiently small k. This bounds sentinel gaps, not the independent selector block or a uniform small-k range.

## 2. Equality at the Hahn obstruction is exceptional

Take h=m(m+1)+1 and write M=h−1. The limiting moment measure is uniform on x=0,...,M; the allowed replacement grid is x=1,...,h. The degree-m Hahn polynomial Q_m for the uniform grid has Q_m(1)=0 at this h. There is no other zero below 1: if two zeros were in [0,1], dividing by their two linear factors would contradict orthogonality by giving a positive sum over the grid. Hence 1 is its smallest zero. Let P=Q_m/(x−1). Then (x−1)P² has zero mean under the original grid and is nonnegative on the allowed grid. Any representation of the first 2m−1 moments must be supported on the zeros of Q_m, by equality in that test. It needs at least m distinct support points, since the original degree-(m−1) moment Gram form is positive definite. Thus all m Hahn zeros must be integers. If N=2m+1, the additional degree-2m test Q_m² is already impossible: it is zero on the forced support but has positive original mean.

For even N test integer zeros using the monic centered recurrence. With y=x−M/2 the uniform-grid [Hahn recurrence](https://dlmf.nist.gov/18.22) has diagonal zero and subdiagonal coefficient
```
β_j = j²[(M+1)²−j²]/[4(4j²−1)].
```
Thus the sum S of squared centered zeros is 2∑_(j=1)^(m−1)β_j. If all zeros are integers then S is an integer because M=m(m+1) is even. Summing via
```
j²/(4j²−1)=1/4+1/[4(4j²−1)],
j⁴/(4j²−1)=j²/4+1/16+1/[16(4j²−1)],
∑_(j=1)^(m−1) 1/(4j²−1)=(1−1/(2m−1))/2
```
shows that 64S is an integer plus [1−4(M+1)²]/(2m−1). Modulo 2m−1 we have 4(M+1)≡7, so integrality forces 2m−1 to divide 45. Thus only m=1,2,3,5,8,23 need checking. Evaluating the terminating [Hahn series](https://dlmf.nist.gov/18.20.E5) on the integer grid gives:
```
m:              1     2       3        5         8        23
integer zeros:  1     1,5     1,6,11   1,15,29   1,71     1,276,551
```
These are exact rational evaluations: start with term 1 and multiply term j by ((j−m)(j+m+1)(j−x))/((j+1)²(j−M)), stopping at j=min(m,x). For m≤3, positive Gaussian quadrature on the m integer zeros does furnish moments through degree 2m−1; for the other three m there are too few integer zeros. This proves the stated equality classification of the limiting problem. In an infeasible case, strict separation from the finite allowed hull persists for sufficiently small positive k.

## Archive draws

- [MRB averaging moment transport](https://github.com/eliottcassidy2000/math/commit/89da12bd14cbf035d5edc1e59cdefd0bea389630): preserve the matched moments while varying the carrier. Here three independent transfers have identical low moments but disjoint correction support.
- [Golden additive boundary](https://github.com/eliottcassidy2000/math/commit/80996e62fd70a7ddda58a8c9d433e88541d6815c): a finite carrier can be designed to satisfy the positivity constraint rather than checked after the fact.
- [Numbers beyond 27 and the common Moran function](https://github.com/eliottcassidy2000/math/commit/806f0d3b321807422205a9ec042ac6d616a098a1): split the generic filtration from its true exceptional rungs. Here arithmetic of one symmetric power sum reduces all exceptions to six finite checks.
