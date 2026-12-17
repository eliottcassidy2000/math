# Conditioning the microscopic spine load: a second PD law and a one-jump limit

In [Hardy's stopped microscopic limit](https://github.com/eliottcassidy2000/abstract-structures/blob/186fd382229dfb2eb305597a9dd13b7d20cf9d78/research/hardy-project03-microscopic-load-before-first-macroscopic-jump.md), stop an independent 1/2-stable subordinator at T∼Exp(A), A=2π², and let M be the microscopic total (already on its x² scale). A regular conditional law given M=m has two different ends:

- As **m↓0**, the normalized ranked microscopic pieces converge in total variation to **PD(1/2,1/2)**, and T/√m has limiting density (u/2)e^(−u²/4) for u>0. The two limits are coupled.
- As **m→∞**, one microscopic jump takes fraction tending to 1. After deleting it, the unscaled leftover point process and stopping time converge in total variation to a fresh 1/2-stable jump process stopped at a **Gamma(2, rate A)** time. Conditional on this time, the deleted jump's arrival time is uniform on the interval and independent of the leftover jumps.

These are two ends of the already limiting microscopic model, not limits of the finite read bank or the original arithmetic cutoff. The winning macroscopic fraction remains independent throughout.

## Small mass: the exact posterior tilt

Write (S,P) for the total and normalized ranked jumps at stable time one. By scaling, (M, normalized pieces) has law (T²S,P) with T independent of (S,P). Put U=S^(−1/2). The change of variable T=√m U gives the exact posterior law of (S,P) given m: tilt its original law by
```
U exp(-A sqrt(m) U) / E[U exp(-A sqrt(m) U)].
```
Also T/√m=U in this description. The time-one density of S is (2√π)^−1 s^(-3/2) exp(-1/(4s)), by Laplace inversion of exp(−√u). Thus U has density exp(−u²/4)/√π. As m decreases, the posterior tilt converges in L¹ to weighting by U; the error is O(√m) since E U² is finite. By the [Pitman–Yor stable total tilting identity](https://www.stat.berkeley.edu/~pitman/433.pdf), weighting a normalized 1/2-stable partition by S^(−1/2) changes PD(1/2,0) to PD(1/2,1/2). Weighting the U density gives the claimed Rayleigh law directly. These are not independent: in the limiting normalized sequence, √δ times the count of masses above δ tends almost surely to U/√π by the Poisson strong law. That statistic recovers the scaled stopping time from the partition.

## Large mass: remove one atom before conditioning

The exact joint density in (t,m) is
```
A e^(−At) · t/(2√π m^(3/2)) · exp(−t²/(4m)).
```
In particular f_M(m)∼m^(−3/2)/(2√π A) and the marginal posterior of T tends to Gamma(2,A). To keep the entire process, use Poisson insertion for the unique candidate atom of size >m/2. If the rest of the point process has mass Z, the removed size is m−Z. Relative to an independent stable process stopped at a Gamma(2,A) time and a uniform point in its time interval, the unnormalized density of the removed process and its location is proportional to
```
(1−Z/m)^(-3/2) · 1{Z<m/2}.
```
Indeed insertion spends the Lévy density (2√π)^−1(m−Z)^(-3/2) per unit time; integrating its location contributes t and reweights the exponential time density by that factor. The displayed likelihood tends to one in L¹, by the bound 2^(3/2). Together with the asymptotic for f_M this shows that the event of such a unique atom has probability tending to one and proves the total-variation limit for the retained configuration. Its total is tight, so (m−Z)/m tends to one. No large-single-jump heuristic is needed.
