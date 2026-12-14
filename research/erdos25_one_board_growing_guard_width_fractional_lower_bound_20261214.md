# One Erdős #25 board defeats every fixed guard width and nearly-full varying caps

[Cauchy's strict hierarchy](https://github.com/eliottcassidy2000/math/commit/fd8399748aa2f6bffa295fb53ace4ac786de0769) uses a different board at each fixed width. One board can defeat all finite widths simultaneously while retaining ordinary density equal to Haar. More strongly, on packet j its physical rows can have k_j+1 distinct prime factors, with k_j~log j/log log j, and a summable k_j-guard bank. For every fixed epsilon>0, **no finite-cost fractional divisor-guard bank can cover a cofinite tail if it is required to omit at least**
```
ceil((1+epsilon) log log j / log log log j)
```
**packet factors in every sufficiently late packet**. The cap is allowed to depend on the packet; guards involving the auxiliary prime can even have unrestricted width. Period 1 is excluded as in the original hierarchy. This is a theorem about containing-cylinder certificates, not about all methods of proving [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Construct one variable-width board

Partition primes into disjoint banks S,U with divergent reciprocal mass in each. Choose j starting large and a small positive constant c, and put a_j=c/[j(log j)^2]. Fix s_*=1/2. Choose k_j largest with s_*^(k_j)/k_j! >= a_j, and s_j=(a_j k_j!)^(1/k_j). The next factorial inequality makes
```
s_* (s_*/(k_j+1))^(1/k_j) < s_j <= s_*,
```
and Stirling gives the announced k_j asymptotic.

From S choose disjoint finite packets P_j with reciprocal mass t_j between s_j and (1+1/k_j)s_j. Before accumulating, skip enough primes that every weight 1/p in that packet is at most s_j/(2 binom(k_j,2)) and at most s_j/k_j. Divergence lets us do this. On drawing k_j independent digits from a packet with probabilities proportional to 1/p, a collision has probability at most 1/2. Thus, writing e_k for the elementary symmetric sum of order k in the packet weights,
```
a_j/2 <= e_(k_j)(P_j) <= e a_j.
```
The upper bound uses t_j^k/k!, and the lower uses the distinct draw probability times that same factor.

For each k_j-subset T of packet j and each auxiliary q in U, let the physical modulus be q product_(p in T) p. The digits at packet primes can all be zero, and the digit at q may be chosen separately for each T and q. These moduli are distinct, squarefree, and activate at their own moduli. Each fixed T already gives divergent reciprocal row sum over q.

Buy the full packet guard on each T. Their total width is bounded by e sum a_j and can be arbitrarily small. Conditional on the guard, the auxiliary congruences have independent probabilities 1/q with divergent sum, so the union of the q rows fills it up to Haar null sets. The full guard union has positive mass and equals the physical union in Haar measure. At an integer cutoff X every activated hit protected by a guard of period d lies at n>=d, so that guard contributes at most X/d to the count. A finite guard prefix gives its periodic density; the summable tail gives an arbitrarily small upper error. Finite physical prefixes give the Haar lower bound. This proves exact ordinary density at the original activation times.

## Fractional lower bound including the auxiliary-prime elimination

A bank assigns nonnegative coefficients to containing divisor cylinders, paying coefficient times reciprocal period. Every row in the cofinite covered set needs total coefficient at least one. Fix T. If its pure guards (nonempty supports in T) have combined coefficient below one, every sufficiently late q row at this T needs the same positive deficit from guards containing its own q. Such guards are distinct across q and each costs at least 1/(q product_(p in T)p) per unit coefficient, even with no width restriction on them. That would be an infinite bill. Hence the pure guards alone must fractionally cover every T.

Put k=k_j and J=k-w_j, where w_j is the cap on the number of packet digits in a pure guard, 1<=w_j<k. Weight each T by reciprocal product of its primes and sum its covering constraint. A pure guard on D of size r<=w_j, with reciprocal width w(D), then buys total weighted coverage at most
```
w(D) e_(k-r)(P_j minus D) <= w(D) t_j^(k-r)/(k-r)! <= w(D) t_j^J/J!.
```
The last step uses t_j<=1. Consequently the actual fractional bill in packet j is at least
```
e_k(P_j) J!/t_j^J >= (a_j/2) J!.
```
The guards charged in different packets are distinct. If J is at least the quantity in the theorem, Stirling gives J! >= (log j)^(1+epsilon/2) eventually. The lower bounds then sum at least a constant times sum 1/[j(log j)^(1-epsilon/2)], which diverges. Every fixed cap meets that omission threshold eventually. More generally the proof gives the direct divergence criterion sum_j e_k(P_j) J_j!/t_j^J_j = infinity; the following fractional upper bound identifies the first-order transition as well.

The generating quantity is a weighted k-set incidence sum, rather than the width of a single preferred guard. This parallels the archive's [marked-overlap divisor cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-marked-overlaps-quantitative-divisor-covers.md) in retaining incidences, but deliberately obstructs all narrow purchases in one family. No logarithmic excess or counterexample is produced.

## Matching fractional criterion and the first-order omission threshold

For an upper bound buy every w_j-subset of the packet with coefficient 1/binom(k_j,w_j). Every k_j-set then receives exactly one unit of coverage. Its bill is at most
```
e_(w_j)(P_j)/binom(k_j,w_j) <= (t_j^k_j/k_j!) J_j!/t_j^J_j
                            <= 2 e_(k_j)(P_j) J_j!/t_j^J_j.
```
The last step uses the distinct-draw bound from the construction. Together with the lower bound this is an exact finiteness criterion for fractional covers, independent of any allowance for auxiliary-prime guards, up to a factor two in each packet bill. The relative error can be made o(1) by taking smaller maximum prime weights in each packet.

Because t_j tends to 1/2, Stirling also shows that if J_j <= (1-epsilon) log log j / log log log j eventually (with w_j>=1), the above upper bills are summable: J_j!/t_j^J_j is at most (log j)^(1-epsilon/2) eventually. In the opposite direction already proved they diverge. Thus the leading constant 1 in the omission scale is sharp for fractional covers on this board. This is quite different from the [integral Turán cost](https://github.com/eliottcassidy2000/math/commit/dc161c7154121b23691e92b390dda336ad144f64); our fractional upper bound makes no claim that an integral bank reaches the same threshold.
