# Erdős #50: a joint bilateral spectrum with sharp Hausdorff and packing dimensions

The all-radius prime-band construction and Euler's alternating-run refinement in fact prescribe **both** local exponents. Let mu be the totient law in log coordinates, and put mu_-(x,h)=mu((x-h,x)), mu_+(x,h)=mu((x,x+h)). For
```
0<=s<=1,       (1+s)/2<=D<=1,
```
there is a stratum on which each of the left, right, and symmetric local exponents has liminf s and limsup D. Both one-sided density ratios tend to infinity at all its points. This stratum has Hausdorff dimension exactly s and packing dimension exactly D, locally in every open interval of the log support. We do not assert that the remaining pairs outside this parameter range are impossible.

In particular at fixed s, the worst-radius blowup can have any exponent from zero to (1-s)/2: on both sides
```
liminf_(h down to 0) log(mu_±(x,h)/h) / log(1/h) = 1-D.
```
For D=1 the ordinary density still diverges, though this logarithmic exponent is zero.

## Growth clock

Use both-end pruning and neighbors from the all-radius construction. Write T_j=log X_j, A_j=sum_{i<=j} T_i, a_j=A_(j-1)/T_j. Set t=2D-1. Arrange
```
T_(j+1)=(1+tau_j)T_j+j²,     tau_j>=1,
liminf a_j=s,                limsup a_j=t.
```
For s,t positive use alternating increasingly long runs of tau=1/s and tau=1/t, or constant if equal. This follows from a_(j+1)=(1+a_j)/(1+tau_j+j²/T_j), which tends to fixed point 1/tau on a long constant run and has no asymptotic overshoot. If s=0<t, use sparse runs with tau tending slowly to infinity, bounded by j; when s=t=0 let tau itself grow slowly. The recurrence always gives T_j-A_(j-1)>=T_1+sum_{i<j}i² and log T_j=O(j log j). Thus both-sided divergence from the earlier estimates survives every switch, including t=1.

## The two competing mass laws

For 16/X_(j+1)<=h<=16/X_j write h=X_j^-beta (constant endpoints change beta by O(1/T_j)). Put Q_j for the product of the marked (p-1)'s through j, so log Q_(j-1)=A_(j-1)+O(j) and log Q_j=A_j+O(j). The preceding proof gives the following lower bounds on *each* side, losing only factors whose logs are O(j log j):
```
h X_j / Q_(j-1)   for h>=C log³ X_j/X_j²,
1/Q_j             for h< C log³ X_j/X_j².
```
The larger-radius line comes from current-band neighbors. In the smaller-radius line the exact current head suffices on the left; on the right it takes a full packet of next-band neighbors. The breakpoint has beta=2+o(1), so the corresponding upper bounds on log(mu_±)/log h are
```
1-(1-a_j)/beta+o(1)  for beta<=2+o(1),
(1+a_j)/beta+o(1)    for beta>=2+o(1).
```
Their maximum is (1+a_j)/2+o(1). Hence every point in this Cantor set has upper local exponents at most D, on both sides and symmetrically. At h=16/X_(j+1), the smaller-radius line bounds the local exponents above by a_(j+1)+o(1); their lower exponents are therefore at most s. This includes s=0.

## Exactness via the two geometric dimensions

Under the Cantor law lambda, each j-cylinder has mass P_j=exp(-A_j+O(j² log j)) and diameter O(1/X_(j+1)). Distinct j-cylinders are separated by c/X_j²: at the first differing prime the difference is of order at least X_i^-2, and the later tails are o(X_i^-2). The preceding Frostman proof works at every exponent below s with liminf a_j=s. Every positive-lambda-measure subset also has packing dimension at least D. Indeed on a subsequence a_j->t it meets at least const/P_j of the separated cylinders, so has upper box dimension at least (1+t)/2=D. The same applies to any positive-measure part of a countable cover, giving the packing lower bound for every positive-measure subset.

For any finite measure, the set where its lower local exponent is at most a has Hausdorff dimension at most a by disjoint-ball covering. Likewise the set where its upper local exponent is at most b has packing dimension at most b: for every b'>b, write it as a countable union of sets where every sufficiently small ball has mass at least radius^b', uniformly in the center in each set, and apply a disjoint-ball count. Let b' decrease to b. Apply these facts to the symmetric mu. Deleting the countable union of its strictly smaller lower and upper strata removes only a lambda-null subset, by the Frostman and packing properties above. On the remaining full-measure set the symmetric exponents are exactly s,D. The one-sided exponents are pointwise no smaller than the symmetric one (mass only decreases), so the two lower bounds become equalities as well, using the one-sided upper envelopes already proved.

These same universal bounds give the Hausdorff and packing upper bounds on the whole stated stratum. A finite prime head localizes as before. At s=0 the Hausdorff lower bound is automatic for the nonempty retained set.

Archive prompts: the modulated Fejer window floor (8f7b15fc), loneliness entropy on a tree (2673e27e), and the rank-one convex-order mass distribution (aa3dd407). They suggested distinguishing geometric entropy at the sibling gap from the density across the two adjoining mass regimes.
