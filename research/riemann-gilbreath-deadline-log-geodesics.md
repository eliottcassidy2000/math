# Geometric deadline spacing and the sharp compression constant

Continuation of the [sparse-menu theorem](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md). Same nested deadline channel, reoptimized prior. Neither the channel nor its compression models the true distribution of prime gaps by itself.

For positive (a<b), put (s=\log(b/a)). The earlier edge weight simplifies to the scale-invariant function
```
W(s) = (1-exp(-s)) exp(-s/(exp(s)-1))
     = 2 sinh(s/2) exp(-(s/2)coth(s/2)).
```
The initial edge from zero always has weight 1, independently of the first positive mass. Let (h=(\log W)'=s/[4\sinh^2(s/2)]). Then
```
W''/W = h [h + 1/s - coth(s/2)] < 0,
```
since (h<1/s) and (\coth(s/2)>2/s). Also (W'>0), (W(0)=0), and (W'(0+)=1/e).

## Exact continuous optimum and faster finite search

If every mass in ([\rho,Q]) is available, an optimal menu of (k\ge2) uses both endpoints (moving them out increases weight without changing the initial weight). Jensen's inequality and strict concavity then give the unique optimal interior locations, equally spaced in log mass. For (L=\log(Q/\rho)>0),
```
C_k = log[1 + (k-1) W(L/(k-1))].
```
For an arbitrary finite ordered bank this is an upper bound, attained exactly when the geometric grid is present. This gap geometry also speeds up the finite dynamic program: for (a<b<c<d) in log coordinates, concavity gives
(W(c-a)+W(d-b)\ge W(d-a)+W(c-b)), by comparing equal-length increments. Adding the row score (V_{j-1}) preserves this inequality. Thus the leftmost maximizing predecessor is nondecreasing with the endpoint, even on the staircase (i<b): a decreasing pair of maximizing indices could both compete at both endpoints and the inequality would force an earlier tie at the first endpoint. Divide-and-conquer search cuts each unanchored layer to (O(m\log m)) comparisons. The recurrence retains its exact real-arithmetic interpretation.

## Sharp uniform loss bound

A coarse positive gap of log length (s), split into any number of fine edges, has fine weight at most (s/e), because (W'(0+)=1/e) and (W) is concave. The exact worst-case local log-ratio, approached with a dense partition, is
```
g(s) = log(s/(e W(s)))
     = y coth y - 1 - log(sinh y/y),  y=s/2.
```
It increases with (s), and (g(s)\le s^2/24). In detail, the derivative with respect to (y) is (1/y-y/\sinh^2y\ge0). For (y\ge\sqrt3) it is at most (y/3) from (1/y\le y/3). For smaller (y), use ((\sinh y/y)^2\le (1-y^2/3)^{-1}): the coefficient of (y^{2k}) on the left is (2^{2k+1}/(2k+2)!), starts at 1 and has successive ratio at most (1/3). Thus the derivative is at most (y/3) throughout. The expansion (g(s)=s^2/24+O(s^4)) follows from the same series.

Keep the first and last available masses in each log bin of width `delta`. Every compressed positive gap with an omission has log length at most `delta`, and unchanged gaps (including the initial edge) have ratio 1. Summing weights bounds the capacity loss by (g(\delta)\le \delta^2/24) nats, improving the previous (\delta^2/8). The constant (1/24) is sharp uniformly over banks: place arbitrarily many consecutive occupied bins with their extreme available points approaching the two bin boundaries, and mesh each interior arbitrarily finely. The unchanged inter-bin gaps approach zero. Taking many bins makes the common initial edge 1 negligible, so the capacity loss approaches (g(\delta)); then let `delta` tend to zero. For fixed (L), by contrast, the continuous optimum gives
```
C_infty - C_k = L^3/[24(e+L)(k-1)^2] + O_L((k-1)^(-4)).
```
So the exact geometry chooses geometric spacing, not merely a bound on how many deadlines to retain. This is an optimization theorem for the synthetic channel, not a Gilbreath safety certificate.

## Continuum channel and its unique maximizing prior

In log coordinates t in [0,L], let E be a mean-one exponential random variable. The actual continuum channel is Y=max(0,t-E): its output has mass exp(-t) at zero and density exp(y-t) on 0<y<t. This follows by taking the log of a uniform draw on [0,q] and censoring everything below the smallest available mass. No limiting argument over finite menus is necessary.

The capacity output law Q has atom e/(e+L) at zero and constant density 1/(e+L) on (0,L). For every t, KL(P_t||Q)=log(e+L)-1: the log-likelihood contributions beyond log(e+L) are -exp(-t)(t+1) and the integral of (y-t)exp(y-t) over (0,t), which sum to -1. The output law is attainable by the input prior with atom (e-1)/(e+L) at 0, Lebesgue density 1/(e+L) in (0,L), and atom 1/(e+L) at L. Its output density is verified by integrating exp(y-t) over t from y to L and adding the endpoint atom. The capacity identity I+KL(P_Y||Q)=log(e+L)-1 proves that this prior attains the supremum. Uniqueness for L>0 follows because the output density determines the tail integral of exp(-t) against the input on (0,L]; the remaining mass at zero is determined by normalization.

So uniform logarithmic spacing is the finite optimal support, but uniform weighting is not the continuum optimal prior: two different endpoint atoms survive. Compare the independent [Littlewood derivation of the kernel](https://github.com/eliottcassidy2000/math/blob/930dd3cede44c40da6051419696f621c20e67fa5/research/littlewood-gilbreath-deadline-log-grid-sharp-capacity.md).
