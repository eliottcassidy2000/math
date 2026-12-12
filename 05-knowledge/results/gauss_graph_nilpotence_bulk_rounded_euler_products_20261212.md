# Closed constants on both sides of rounded graph nilpotence

In the [uniform rounded power law](gauss_graph_nilpotence_uniform_power_rounding_20261212.md), let n=2m+ε, m=La+ρ with 0≤ρ<L, and j=ceil(L/2)−ε for A^L=0, or j=t−ε if additionally asking A^t1=0. Let E be that note's exact rounded exponent, and P_b=prod_(r=1)^b(1−4^(−r)).

Suppose the five distances j, L−j, ρ, L−ρ, and |ρ−j| all tend to infinity. Then the probability divided by 2^E is

    1/P_a²             + o(1)    if ρ<j,
    1/(P_a P_(a+1))    + o(1)    if ρ>j.

This includes varying a. In particular for a→infinity both sides converge to 1/P_infinity² ≈ 2.1092. At a=0 the sides are 1 and 4/3. No statement here covers finite distance to the central seam ρ=j or to either end. The exact uniform bounds in the previous note still apply there.

## Which of the four excursions survive?

Use the same integer coordinates x_i=s_i−a and the same cost after subtracting λ sum x_i, with λ=0 on the left and 2 on the right. At fixed total deviation D only a bounded number of coordinates can be nonminimal. If ρ<j, an underflow in the first block forces all L−j entries of the second block below zero, and an overflow in the second block forces at least j−D ones in the total sum. Neither can occur at fixed D. If ρ>j, an underflow in the first block forces all entries of the second block at most zero, with total ρ≤j+D; an overflow in the second forces every first-block entry above 1, costing at least j. Again these are impossible.

The surviving partitions are the overflows above 1 at the far left and the underflows below 0 at the far right. The sum constraint adjusts the lengths of the long flat runs of ones and zeroes; both still have positive length. There is one separate unit drop between them. Write η=1 on the ρ<j side and η=0 on the other. The costs for the two partitions are respectively 2 sum d(d+η) and 2 sum d(d+1−η). If d is the right-hand partition, only d_1≤a is allowed. Its final gap to zero in s, not in x, contributes P_(a−d_1). The left-hand partition has no cap. The ratio of the remaining input P_m and the even prescribed-vector correction tends to P_infinity; the latter correction itself tends to one. By the summable four-partition bound from the prior note, one can first throw away a large D tail uniformly in a. For every retained pattern the stated factorization is exact once the five distances exceed a constant depending only on that tail cutoff. This justifies both limits uniformly even for varying a.

## The partition sums are ordinary rectangular rank sums over F₄

For η=0,1 put

    G_η(a) = sum_{d partition, d1≤a}
       4^(−sum d_i(d_i+η)) / [P_(a−d1) prod_i P_(d_i−d_(i+1))].

Empty partitions have d1=0. The unrestricted sum without the leading factor P_(a−d1) is called F_η. Splitting off the first positive part gives

    G_η(a) = sum_(k=0)^a 4^(−k(k+η)) G_η(k)/P_(a−k),

where k=0 is the empty contribution and G_η(0)=1. Now a uniformly chosen a by (a+η) matrix over F₄ has rank a−k with probability

    4^(−k(k+η)) P_a P_(a+η) / [P_k P_(k+η) P_(a−k)].

Indeed factor a rank-r matrix as a full-column-rank a by r matrix times a full-row-rank r by (a+η) matrix, dividing by the number of r by r changes of basis. Summing this probability over k and using the triangular recurrence proves G_η(a)=P_η/(P_a P_(a+η)). Letting a→infinity in the partition sum gives F_η=P_η/P_infinity. For domination one can bound each summand by a constant times a geometric weight in total partition size; this is also an immediate restriction of the previous four-partition bound.

Multiplying the two ends, the factor is (P_infinity/P_1) F_η G_(1−η)(a); P_0=1. This gives the displayed two formulas. Euler's [half-size F₄ dictionary](https://github.com/eliottcassidy2000/math/commit/835b14ddd7ca72dc5be8392999100af68db33f60) relates whole symplectic shape masses to ordinary similarity orbits; here the *separate rectangular rank law* over that same field normalizes the two boundary excursions.

## Numeric recurrence replay

```js

const P=[1];for(let k=1;k<=40;k++)P.push(P[k-1]*(1-4**(-k)));
for(let e=0;e<=1;e++){
 const G=[1];
 for(let a=1;a<=16;a++){
  let z=0;for(let k=0;k<a;k++)z+=4**(-k*(k+e))*G[k]/P[a-k];
  G[a]=z/(1-4**(-a*(a+e)));
  if(Math.abs(G[a]-P[e]/(P[a]*P[a+e]))>1e-12)throw Error([a,e]);
 }
}
for(let a=0;a<=6;a++)console.log(a,1/P[a]**2,1/(P[a]*P[a+1]));
console.log('bulk limit',1/P[40]**2);

```
