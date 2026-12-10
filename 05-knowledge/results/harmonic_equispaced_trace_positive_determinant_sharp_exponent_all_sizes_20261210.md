# The sharp positive determinant exponent for any number of equally spaced charts

December 10, 2026. The exact small-board formulas through [six charts](https://app.slack.com/archives/C0CR5PHT4LR/p1796887880803349) and [seven charts](harmonic_seven_equally_spaced_charts_exact_positive_trace_cost_20261210.md) suggested a repeated-parity construction. Its exponent is in fact **sharp for every number of charts**. The proof does not assume a parity class is repeated: it groups readings by comparable size and proves that every possible hierarchy costs at least the parity recurrence.

On the monogenic integer chart board at 0,s,…,(n−1)s, let D_n(s) be the minimum determinant of positive integral forms making multiplication by the chart coordinate self-adjoint. Then, for fixed n and integer s≥2,
    D_n(s) = Θ_n(s^E(n)),
    E(0)=E(1)=0,
    E(n)=floor(n/2) ceil(n/2)+E(floor(n/2)).
Equivalently,
    E(n) = [n²−sum_{j=1}^n oddpart(j)]/2.
The first exponents are 0,1,2,5,7,11,14,21,25 on n=1,…,9. In particular eight charts really cost order s^21. Constants and exact minimizers at higher chart counts are not asserted.

## From the trace determinant to ordered size groups

The [self-dual weighted trace](https://app.slack.com/archives/C0CR5PHT4LR/p1796887371876549) identifies each balanced integral form with a twist g in the monogenic order. Positivity is exactly the alternating sign condition on g(xs) at the n ordered integer chart indices x. The determinant is the product of their absolute values.

Fix n. Interpolation on any subset S of the grid has a uniform sampling bound: if f_S is its interpolant, then at every grid node |f_S|≤C_n times the largest value on S. Indeed all Lagrange weights depend only on the integer chart indices, not on s. If the sampled function was an integer polynomial, f_S is integral, being its monic remainder.

Sort the absolute values of g and split into groups where adjacent magnitudes have ratio larger than a fixed B_n>2C_n. Values in each group remain within a bounded factor B_n^(n−1). Consider a group of size m following k lower-magnitude readings. Subtract the interpolant on those k lower nodes and divide by their monic product Q_S. On the current group the subtraction is less than half the original value, so it preserves all signs. Division multiplies signs by (−1) to the number of removed nodes to the right, and divides magnitudes by constants times s^k. Thus the residual signs, on the remaining ordered set of N=n−k possible nodes, alternate again. The current group keeps m of these nodes, so it has at least c=max(0,2m−N−1) sign changes: each deleted node can lose at most two changes.

Take the integral remainder of the quotient on these m nodes. Its degree is at least c by sign changes (and it is nonzero even if c=0); its leading coefficient is a nonzero integer. Reading that coefficient by a divided difference on the grid forces some residual value ≫_n s^c. By comparability, every original magnitude in the group is ≫_n s^(k+c). Multiplying over the groups gives a lower exponent equal to the minimum over all such group compositions. Algebraically that minimum M obeys
    M(0)=0,
    M(n)=min_{1≤m≤n} {m(n−m)+m max(0,2m−n−1)+M(n−m)}.
Thus this proof permits arbitrary size plateaus and non-parity groups, rather than assuming the eventual minimizer's shape.

## The odd-part inequality solves the recurrence

Let E be the claimed parity recurrence and put O(j)=oddpart(j). Its first difference is
    E(n)−E(n−1)=n−(O(n)+1)/2.
For odd n this follows immediately from the recurrence; for n=2r the difference is r plus the difference at r. Summation gives the displayed formula.

We need the elementary interval inequality
    sum_{j=a+1}^{a+d} O(j) ≥ d²       whenever a≥d−1.
Induct on d. The odd positions contribute their exact arithmetic-progression values, and the even positions give the corresponding shorter interval after dividing by two. To make the four parity cases explicit, the least starting a of a given parity and the resulting lower bounds are:
    d=2r,   a even:  odd sum ≥ 3r²;        even sum ≥ r².
    d=2r,   a odd:   odd sum ≥ 3r²;        even sum ≥ r².
    d=2r+1, a even:  odd sum ≥ (r+1)(3r+1); even sum ≥ r².
    d=2r+1, a odd:   odd sum ≥ r(3r+2);    even sum ≥ (r+1)².
In each line the half-index interval starts at least its own length minus one, so induction applies. Each total is d².

Now argue inductively that M(n)=E(n). Write k=n−m. For k≥floor(n/2) the sign-change penalty is zero. The required inequality E(n)−E(k)≤k(n−k) is exactly the interval odd-part bound above, with a=k and d=n−k. Equality is available at k=floor(n/2) by the definition of E.

For k<floor(n/2), the candidate cost instead becomes (n−k)(n−k−1)+E(k). Over this range it decreases as k increases, since its next difference is −2(n−k−1)+[E(k+1)−E(k)]<0. At the last such k=r−1, r=floor(n/2), it is already higher than E(n): for n=2r the excess is r−[E(r)−E(r−1)]≥1, and for n=2r+1 the excess is 2(r+1)−[E(r)−E(r−1)]>0. This completes the lower bound.

## Matching construction

Freeze the majority parity class (ceil(n/2) nodes) at its required signed unit value. Multiply an alternating twist for the other parity by the monic product of the frozen linear factors, then add the frozen unit. On the residual grid of spacing 2s that product alternates sign, and its magnitude at each residual node is a nonzero constant times s^ceil(n/2). For s≥2 the added unit changes no required sign. The determinant costs at most a constant times s^[floor(n/2)ceil(n/2)] times the inner determinant. Iteration proves the matching upper bound.

This theorem is an exponent law for a rigid one-dimensional integral chart grid. It does not infer positivity of an arithmetic surface or solve the scaled cyclotomic norm minimum. Its structural point is that retaining the ordered size groups and the signed quotient after each deletion gives the full exponent, while the top divided difference alone does not.
