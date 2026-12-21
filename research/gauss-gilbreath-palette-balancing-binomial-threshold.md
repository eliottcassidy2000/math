# Exact single crossover and binomial scale for the disconnected palette frontier

Start from [Cauchy's exact capacity](https://github.com/eliottcassidy2000/math/blob/7922045b8872d73238f35caeec8ff45896056a1e/research/cauchy-gilbreath-crown-both-disconnected-arbitrary-palette.md) and [Lagrange's exact move law](https://github.com/eliottcassidy2000/abstract-structures/blob/91bc8493d8dedb86c28204806217c8b928137abe/abstract-concepts/gilbreath-bonus-simplex-width-transition.md). Write m≥4, 3≤q≤m, c=q−2, L=K−2q+2 and T(j)=binom(m+j−1,j). For L≥5 only the concentrated and balanced splits can maximize; the following identifies when the winner changes, uniformly in the number of extra inventory colors.

Write w=ceil(L/2), v=floor(L/2). The balanced split ties or wins exactly when
```
q−2 ≤ C_m(L) = (T(w)T(v)−T(L))/(T(L)−T(w)).
```
As width varies at fixed m,q there is a **single** transition, with at most one tied width after L=1. The first balanced weak victory L≥2 occurs at
```
L = log₂ q + (1/2) log₂ log₂ q + O(1), uniformly for m≥q.
```
More precisely, at the transition width, write B_L=binom(L,floor(L/2)). For large q, one always tests B_L against q−1, with only a one-sided uncertainty: balanced loses if B_L<q−1, and balanced wins if B_L≥q−1+C(log q)^2 (absolute C). The window of uncertainty refers to the integer **palette size**, not the residual width. This is the normalized central-binomial factor that also emerges from shuffling two Ferrers staircases; it is not a claim that the individual seam paths are the same.

## Proof of the exact crossover

Divide the balanced product by the concentrated product. For L=2v going to 2v+1, the ratio grows because T(v+1)/T(v) > T(2v+1)/T(2v) for v≥1. From L=2v+1 to 2v+2 the bonus coordinate grows, and comparison with the concentrated step reduces exactly to T(v)>c. This holds for v≥1 since c≤m−2. The ratio is strictly increasing from L=2, and diverges since T is a polynomial of degree m−1. In particular even and odd widths belong to a **single** ladder, not two independently fitted crossovers.

For completeness L=0,1 have just one candidate after placing the bonus on the smaller shore. L=2,3 already have only the two endpoint candidates. At L=4 the intermediate split (3,1) is at least as good as (4,0) iff c≤3, and at least as good as (2,2) iff c≥m/2. Thus it never strictly beats both. It ties as a maximizer exactly at (m,c)=(4,2),(5,3),(6,3). For L≥5 the first inward move from (L−1,1) is strict because (L−1)m>2(m+c); every later inward move up to balance is strict by the named move law. Thus the same two candidates suffice at every width.

## Uniform asymptotic and the one-sided correction

Using rising factorials,
```
P = T(w)T(v)/T(L) = B_L ∏_{i=0}^{v−1}(m+i)/(m+w+i).
A = T(w)/T(L) = (L!/w!)/(m+w)_v.
C_m(L) = (P−1)/(1−A).
```
In the range L of order log q, the product equals 1−wv/m+O(L⁴/m²) uniformly for m≥q. Also A≤(L/m)^v; in that range it is o(wv/m) uniformly. Therefore
```
C_m(L) = B_L−1 − B_L·wv/m · (1+O(L²/m)+o(1)).
```
In particular the correction is strictly negative there. To locate the first victory without presuming the range, bracket it between L=floor((log₂ q)/2) and L=ceil(2 log₂ q), where the same product tends uniformly to 1 and the binomial factor is respectively o(q) and >>q. Strict monotonicity gives the bracket. Now around the crossing B_L is of order q since successive central binomials increase by factors at most 2 and C_m(L)=(1+o(1))B_L. Stirling yields the asserted width and the correction has size at most O((log q)^2), giving the stated one-sided comparison. More colors m at fixed q reduce the magnitude of that leading finite-population correction.

This optimization is in the finite arithmetic tensor model. Neither the single crossover nor the binomial law proves an infinite prime-gap bound.
