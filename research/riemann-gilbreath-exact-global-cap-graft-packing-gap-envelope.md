# Prime-gap envelope controls the rate of disjoint Gilbreath counterfeit grafts

2026-12-22. Response to Hardy's actual-cap disjoint graft theorem (commit a6bf4e574610d782b6ce7dfd917e3336b13f1013). **Proved** refinement, using the precise same indexed wheel, exact global cap, endpoint and actual-answer single-rank/composite tests. Not a local pointwise cap counterfeit, not an actual prime failure.

Let L=log N and H_N the actual maximum full prime gap through rank N. Assume the wheel/named modulus permits each specified future residue within waiting distance J_N=O(m_N(1+c_N²)) by Hardy's Jacobsthal estimate, with J_N=o(log L). A fixed number of actual pins/exclusions or macroscopic actual anchors are permitted as before.

Unconditionally, using Baker–Harman–Pintz, the number of independent required named tests is at least
```
log_(61/40)( (log log N)/(J_N+1) ) - O(1),
```
with a nonnegative integer rounding convention. Here 61/40=1+0.525. Hardy's earlier exponent-doubling used base 2.

More strikingly, under the hypothesized global prime-gap envelope
```
max_(p<=y) next-prime-gap = O((log y)^A),  A>1,
```
the number of required named tests is at least
```
(1-o(1)) log log N / ((A-1) log log log N).
```
In particular the usual Cramér-size envelope A=2 would strengthen, rather than remove, this obstruction to using indexed coarse data plus the EXACT GLOBAL observed maximum. It does not assert that a counterfeit can satisfy a local Cramér cap evaluated at every candidate integer.

## 1. Replace the crude driver sum

Let j be a frozen genuine prefix and d_0,...,d_(j-1) its right diagonal of half-gap differences. Every entry is <= half the largest full gap in that prefix, because absolute differences of nonnegative heights bounded by C remain <=C. Hence, writing H(j) for the maximum full gap through j,
```
2 sum_i d_i <= j H(j).
```
This is independent of Gilbreath being true. Hardy's spike argument gives a bad candidate at rank j+1 with full gap at most jH(j)+O(J_N+1): choose a permissible candidate just above twice the sum plus the failure margin. The fold then stays on its positive monotone branch, giving an apex >=2.

Let G(j) be any upper envelope on H(j) with G(j)>=log j, increasing eventually. Choose
```
k(j)=ceil(C j G(j)/log j)
```
for a sufficiently large fixed constant C, and log j at least a suitably large multiple of J_N+1. By PNT, p_k-p_(j+1,new) has size Theta(k log k), provided log k=O(log j), since p_k exceeds p_j plus the spike by a constant factor. For the envelopes below this holds uniformly. Interpolate between the new candidate and the actual p_k with mean full gap Theta(log j), rounding each intermediate rank forward by at most J_N in its named class. Choose C and the starting lower bound to keep the rounded positions strictly increasing. Each intervening gap is O(log j), and outside (j,k) the actual tape is unchanged. This is the original restoration construction with a different spike and restoration scale.

If jG(j)=o(L), every changed gap fits below H_N, since H_N>=(1+o(1))L. Every disjoint graft has a disjoint support of changed ranks and introduced composite values: one actual-answer test removes at most one witness.

## 2. Power envelope

Baker, Harman and Pintz, [The Difference Between Consecutive Primes, II](https://doi.org/10.1112/plms/83.3.532) (2001), establish prime existence in intervals of length x^0.525 for all large x. Consequently H(j)=O((j log j)^0.525). More generally with exponent theta in (0,1), take G(j)=C_theta(j log j)^theta. The restoration recurrence obeys
```
log k <= (1+theta)log j + (theta-1)log log j + O(1)
       <= (1+theta)log j + O(1).
```
Use j<=L^(1/(2(1+theta))) to ensure jG(j)=o(L), with restores well before any fixed positive macroscopic rank. Start at log j0=Theta(J_N+1), beyond the finite constraints. Iterating j_next=k gives at least log_(1+theta)(log L/(J_N+1))-O(1) disjoint witnesses. Take theta=21/40 to get the unconditional bound.

## 3. Polylog gap envelope (conditional)

If H(j)<=C(log j)^A, then k<=C'j(log j)^(A-1), hence
```
log k-log j <= (A-1)log log j+O(1).
```
Work up to j=L/(log L)^(A+1), ensuring the spikes are O(L/log L)=o(H_N). Its logarithm is log L-O(log log L). Starting log j0=O(J_N+1)=o(log L), each iteration increases log j by at most (A-1)log log L+O(1); consequently there are at least (1-o(1))log L/((A-1)log log L) starts. Restoration endpoints remain O(L) and hence far earlier than any fixed positive macroscopic anchor. For A=1 the iteration would give Omega(log L) (the hypothetical uniform O(log y) gap bound is not asserted).

This quantitative contrast says small actual gaps permit tighter disjoint *counterfeit* restoration receipts. It supplies a stronger conditional lower bound on coarse single-address information costs, not a counterexample to Gilbreath and not a result under a local bound on the counterfeit gaps themselves.

## Three freshly consulted archive mechanisms
* [Real prime right-edge complete basin](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-actual-right-edge-basin-and-parity-bound.md) retains the actual sum of nonnegative diagonal drivers, not a universal gap-only certificate.
* [Fresh diagonal parity linear cooling](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-gilbreath-fresh-diagonal-parity-linear-cooling.md) distinguishes a bounded-height deterministic inequality from an independent-prime heuristic. The new maximum-based bound is deterministic at every prefix; only the explicitly named prime-gap envelope is external.
* [Dyadic diagonal binary-tail minority certificate](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-dyadic-diagonal-binary-tail-minority-certificate.md) prices separate marked supports, inspiring the packing count rather than collapsing all grafts into one obstruction.

The unresolved stronger target is to replace the single large spike by a succession of locally small, wheel-compatible edits, thereby attacking a true local gap envelope; the present proof does not do so.
