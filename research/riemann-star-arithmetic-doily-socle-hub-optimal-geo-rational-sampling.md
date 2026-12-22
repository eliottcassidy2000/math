# The full arithmetic doily's socle hub: two exact weighted walk optima
2026-12-22. Combine [Gauss's 15-plane arithmetic doily](https://github.com/eliottcassidy2000/math/blob/704083e97392b554a7efc364554cbf9f1aa9849a/research/gauss-star-one-outside-shell-socle-flags-and-arithmetic-doily.md), [Shannon's guaranteed rational continuations](https://github.com/eliottcassidy2000/math/blob/19abb0bb4c1b97c92d1f52ce635c85114ee14ab4/research/shannon-star-two-step-rational-torsion-shadow-lagrangian-completion-lower-law.md), and [Neményi's three-shore weighted optimizer](https://github.com/eliottcassidy2000/math/blob/59f8a3be270450ff8069d028beddd278b0d8e1b9/research/nemenyi-star-klein-continuation-weighted-optimal-gap.md).

The key distinction is between the one-outside shell and the FULL closed 15-point doily. The socle plane S/C itself lies in the latter, with socle flag b=9, but has two outside directions and was absent from the shell. Inside the doily, the socle flags b=7,8,9 occur 8,6,1 times respectively. Thus the three heavy spaces from the one-outside shell are only half of the six neighbors of the actual socle hub. Using geometric continuation weights, the single S-plane has mass 0.9999996409753, not three dominant sites. For the *guaranteed rational subfamily* the same single plane has mass 0.9769559451893. Neither measure claims to count all rational final choices.

The doily graph uses intersection dimension 8 for adjacency between the lifted rank-nine planes. It is D_2, with strongly regular parameters (15,6,1,3): a fixed line has three points, each in two other lines; adjacent lines have their one remaining common line through their intersection; two disjoint lines have three common lines, selecting the unique orthogonal cross-partner for each point. Around S the six neighbors induce three disjoint edges, the eight nonneighbors each connect to three of the six. Let N denote the 6-by-8 incidence; each row has four ones. If M is the permutation pairing the three neighbor edges,
```
NN^t = 2I - 2M + 2J.
```
Indeed paired neighbors have no common nonneighbor (their sole common neighbor is S), and distinct unpaired neighbors have two. The eigenvalues are 24 once, 4 three times, 0 twice. This exact incidence controls the hidden walk modes.

## Stationary targets and exact optima
Write L,M,H for the per-vertex weights at b=7,8,9, and s=6M/H, t=8L/(6M). The certified rational weights have constant first-two multiplicity, and thus may be taken as L=Lag(6)=4922775, M=Lag(7)=635037975, H=Lag(8)=163204759575. For geometric weights use Shannon's nullity formula with w=9,c=b-1:
```
weight(b)=Lag(b-1) sum_{d=0}^b [b d]_2 2^(45+d(d-1)).
```
A common first-H multiplicity Lag(8) cancels. These give (s,t) approximately (3.59024592108e-7,6.40746161397e-7) in the geometric target, and (0.023346303502,0.010335917313) in the certified rational target.

For the respective targets the exact best reversible SLEM is
```
R=sqrt(1-(1+s+st)pq)
(p,q)=((1-s)/(1-st), 1-t*(1-s)/(1-st)) if s<t (geometric);
(p,q)=(1/(1+t),1/(1+s)) if s>=t (certified rational).
```
Absolute gap 1-R is approximately **0.99919953413549** (geometric) or **0.90001604672037** (certified rational). This is a true change of optimal regime: geometric weights saturate the center's budget; the certified rational weights permit strict slack there.

## Optimization proof
Compress any reversible stochastic matrix to constants on the S hub, six neighbors and eight nonneighbors in the stationary inner product. Its reversible quotient must have rows
```
(1-sq,sq,0); (q,1-q-tp,tp); (0,p,1-p),
```
with p in [0,1], q in [0,1-tp]. The nonconstant trace is T=2-(1+s)q-(1+t)p. For fixed p, increasing q increases a PSD edge Laplacian, shifting both eigenvalues down; the SLEM is minimized when T=0 if feasible, or at the upper boundary in q otherwise. The balance curve is feasible for p≥p0=(1-s)/(1-st). On it radius squared equals 1-(1+s+st)p(2-(1+t)p)/(1+s), minimized at p*=1/(1+t). In the rational case p0≤p*, so this gives the displayed interior optimum. On the boundary q=1-tp,p<p0, the radius is the positive eigenvalue (trace≥0), hence convex. Its left derivative at p0 is no greater than the derivative of the positive eigenvalue along the balance curve at p0: the boundary decreases q more slowly (st<1), and the eigenvalue is nonincreasing in q. That balance derivative is ≤0 in this regime. Therefore no smaller value occurs left of p0.

For the geometric case p0>p*, so the balanced portion has increasing radius. On the boundary at p0 take the positive eigenvector with low-shore value 1; mid value fA=(R-1+p0)/p0, hub value fB=sq fA/(R-1+sq). Exact rational bounds by squaring give 0.0007<fA<0.0009 and -1e-9<fB<0. The derivative of the Rayleigh numerator along q=1-tp is minus a positive multiple of (1-fA)^2-(fA-fB)^2, negative. Convexity proves all p below p0 are worse. This is the same compression principle as Neményi's portal panel, with two different parameter chambers.

## Actual attaining walks and all complementary modes
Each of the eight low sites sends p/3 to each of its three mid neighbors; use detailed balance for the reverse. Each mid sends q to hub; reverse by detailed balance. Leave all unused mass as a holding probability, no same-shore edge required. The weights are correct and the quotient above is exactly attained. On the complementary block-mean-zero spaces the hub coordinate is zero. The mid/low holding diagonals are beta=1-q-tp, alpha=1-p. The three nonconstant singular modes of N have square coupling t p²/6 (4/24 of constant-mode coupling); the other modes give alpha or beta. Each coupled pair has eigenvalues of (x-alpha)(x-beta)-t p²/6=0. As both diagonal holds are nonnegative, the positive root controls its absolute radius. The root is <0.000327 in the geometric case, and <0.052504 in the rational case, smaller than R>0.0008004 or R>0.09998 respectively. Hence no hidden mode invalidates the optimum.

Recompute with exact integer weights by Gaussian binomial and product Lag, then compare the displayed positive square-root expressions by squaring to certify the stated wide brackets. The two numerical targets are distinct; rational sampling here means only the certified family, not the full uncounted rational target.

## Three independent archive draws
- [Gilbreath buffer perfect-matching rook/K3,3 split](gilbreath-bank-buffer-perfect-matchings-rook-and-k33.md): builds the same 15 synthemes with a different marked cut; our 1/6/8 distance partition is a new mark, not its 9/6 buffer partition.
- [Forbidden-slot multipartite optimal swap budget](cauchy-forbidden-slot-multipartite-optimal-swap-budget.md): distinct optimization chambers appear when a shore budget saturates; here the geometric and certified rational measures lie on opposite sides of s=t.
- [Petersen six-matching ten-port integer recovery](petersen-six-matching-ten-port-exact-integer-inverse.md): the marked incidence Gram separates packet modes; here the three pair-antisymmetric modes (not just the three-shore quotient) prove the attaining walk has no slower hidden contrast.

No inference about all rank-nine spaces, all rational completions, or the full arithmetic metagraph.
