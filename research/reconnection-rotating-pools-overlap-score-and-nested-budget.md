# Rotating pools: exact overlap tax and optimal nested budgets

The [fixed-pooling law](https://github.com/eliottcassidy2000/math/blob/982ae1b5889ef2093ab8d4546ae90ef083f68809/research/reconnection-pooling-exact-information-budget.md) retains species of calibration and reinforcement information. Let the deterministic partition now be allowed to change from draw to draw. The result below is an exact finite **projected-score** identity under the independent null. It does not assume or assert that a likelihood Gaussian limit continues for arbitrary rotating schedules.

Let X_t be independent with the same full-support label law p. Let P_t be the orthogonal projection in mean-zero L²(p) onto the functions of the reported bin at time t. If e_t is the number of bins minus one, rank(P_t)=e_t. Let A be the sum of the original single-label calibration score a(X_t), with mean-zero a; let B be the sum over unordered pairs s<t of h(X_s,X_t), with h(i,j)=1_(i=j)/p_i−1. Write A*,B* for the conditional expectations given the sequence of reported bins.

## The overlap theorem

Exactly
```
Cov(A*,B*) = 0
Var(A*) = sum_t ||P_t a||²
Var(B*) = sum_(s<t) tr(P_s P_t)
        = [tr((sum_t P_t)^2)−sum_t e_t]/2 .
```
An individual overlap equals
```
tr(P_s P_t)=sum_(U in partition s, V in partition t)
             p(U∩V)^2/(p(U)p(V)) − 1 .
```
Indeed h is the integral kernel of the identity on centered L²(p). Conditioning a pair read applies P_s on one variable and P_t on the other. The squared norm of that kernel is the squared Hilbert–Schmidt norm of P_s P_t, namely tr(P_s P_t). Each such conditioned kernel is still mean-zero in either input. Thus distinct pair terms, even if sharing one endpoint, are orthogonal, and single-label terms are orthogonal to all pair terms. The displayed intersection form follows from the normalized bin indicator bases on full L²(p), subtracting their common constant. Neither the two bin counts nor the common coarsening of their partitions determines this overlap.

In particular, for any chosen numbers of bins the largest possible reinforcement score variance is **sum_(s<t) min(e_s,e_t)**. Equality holds exactly when the partitions form a chain of refinements, with equal-size partitions identical. The bound follows by comparing projection trace with the smaller rank; equality requires its range to be contained in the other range. A partition chain realizes all pairwise bounds simultaneously. With only a fixed sum of e_t, and every allowed rank available, the optimum therefore balances the ranks to differ by at most one: sum of minima equals ((k−1) sum e_t−sum_(s<t)|e_s−e_t|)/2, and balancing two entries differing by at least two reduces that absolute-difference penalty. This is a joint design rule, not a bound on every adaptive query scheme.

## Two distinctions

**Four labels.** On uniform labels represented by two bits, the three binary reports “first bit”, “second bit”, and “XOR” have mutually orthogonal centered ranges. Each is a two-bin read. Alternating uniformly among the three keeps asymptotically one third of the variance of a fixed binary read, and one ninth of the all-label variance. No term whose two endpoints see different reports survives. Reading the three reports on the *same* label would instead recover the label; alternating them on fresh labels does not.

**Calibration versus nesting.** At full shares proportional to (1,2,3,4,9), two bins have the unique calibration-optimal cut 12|349 (notation lists sizes), while three bins have unique optimum 1|234|9. These are not nested. In size units, maximizing calibration is maximizing sum h²/(sum sizes in the bin); sorting and weighting constitute scalar least-squares clustering, so it suffices to check contiguous bins. Distinct scalar positions and distinct active centroids ensure any optimal clustering is contiguous, including boundary ties. The two-bin candidate values in left-to-right cut order are 17/9,91/48,47/26,77/45; the three-bin values by cut pairs (1,2),(1,3),(1,4),(2,3),(2,4),(3,4) are 33/16,137/65,19/9,77/39,127/63,67/36. The two optimal partitions have reinforcement overlap 83/216, rather than the optimum 1 attainable by nesting. Thus preserving the best single-draw calibration at both budgets can require an actual loss in joint reinforcement.

The exact correspondence is to the projected tangent scores (the first derivatives in the independent calibration and small-reinforcement directions). It does not assert that those scores give a full finite likelihood or that they transport a global arithmetic object.

## Time-varying noisy channels

The same proof extends [Euler's single-channel fourth-power law](https://github.com/eliottcassidy2000/abstract-structures/blob/257b6c2e3964a7b6315d0d8a13341dcb82be99a5/marked-matching-walk/noisy-port-fourth-power-information.md) when the readings at separate times use different independent channels. For centered conditional expectation C_t from label functions to output functions, put G_t=C_t* C_t. The variance contribution of pair s,t is exactly tr(G_s G_t), and single-draw calibration contributes ⟨a,G_t a⟩. For fixed spectra of G_s,G_t, diagonalizing both expresses their overlap as the weighted sum of squared orthogonal-basis overlaps, a doubly stochastic array. Thus the maximum is the scalar product of their sorted eigenvalues; common eigenvectors in this order give simultaneous equality for all pairs if such channel alignment is realizable. In particular known erasure gives G_t=retention_t·I and silent independent resampling gives G_t=retention_t²·I, reproducing the two different information prices even under heterogeneous retention.
