# Exact all-order carry transfer for Principia's signed 81/64 alphabet

Follow [Principia's public zero-trace notes](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md), which give the support and energy of the backward difference set. For length L consider the **integer** signed word values C(d)=sum_i d_i 81^(L-1-i) 64^i, d_i in {-1,0,1}. For q>=1 let E_q(L) count equal sums of q such values on either side, with ordered word tuples. This is an unpinned integer moment, not a moment of the pinned modular obstruction.

Let w_a = [X^a](X^-1+1+X)^(2q), with w_a=0 outside [-2q,2q]. For K=max(0,floor((2q-64)/17)), set the transition matrix on states -K,...,K to M_(u,v)=w_(81v-64u). Then **E_q(L)=(M^L)_(0,0)**. Below q=41 all moments are exactly w_0^L, including the fourth-moment energy 19^L.

## Why the reachable states are exact

The coefficient differences a_i satisfy |a_i|<=2q, with independent multiplicities w_(a_i). Their weighted integer sum is zero precisely when their polynomial vanishes at 64/81. The primitive rational-root factor 81X-64 divides it integrally (Gauss's lemma), giving a unique finite carry sequence a_i=81b_(i-1)-64b_i with zero outside both ends. Read right to left. The first crossing from |u|<=k-1 to |v|>=k requires |81v-64u|>=17k+64. Thus all actual states lie in [-K,K]. Every level k<=K is reachable in its sign by unit climbs, with transition costs 17k+64. For K>=1, returning from k to k-1 uses 17k-81, also in [-2q,2q]; negative states follow by symmetry. This proves the exact finite state size.

## The first new chamber: q=41,...,48

Here K=1 and upon grouping signs the transfer for returns is
```
[ w_0  2 w_81 ]
[ w_64   w_17 ]
```
with no direct +- transition (it would cost 145). At length two the correction is exactly 2 w_64 w_81, so the first new integer collision is at moment q=41, not at q=32 despite the 64 in the formula. At q=41, w_81=82. At higher depths the growth is governed by this positive two-by-two matrix, rather than independent digit choices.

The sum of the coefficient differences is 17 times the signed sum of the internal carry states. Thus equality of ordinary digit sums is enforced by adjoining a formal variable z marking the destination state v to the transfer, and taking the z^0 coefficient of the return. In the first chamber the earliest nontrivial balanced collision has length four: use the two opposite excursions 0→1→0→−1→0. Lengths two and three allow a nonzero carry only of one sign, since direct sign change is forbidden. This separates equal-digit-sum aliases from ordinary energy without changing the exact integer alphabet.

## Archive connections and next step

- [The single-coordinate integral Čech retract](../05-knowledge/results/absolute_cyclotomic_one_coordinate_integral_cech_retract_20261210.md) is a useful model for replacing multiple local checks by one integral polynomial comparison. Here the primitive factor 81X-64 itself supplies the hidden carry coordinate, with no division in a residue chart.
- [The repeated-bias Hankel normal form](../05-knowledge/results/chan_pak_repeated_bias_hankel_normal_form_20261210.md) suggests checking the return transfer by a short Hankel recurrence rather than enumerating words. In the first chamber the Hankel rank is exactly two (the first two moments have determinant 2w_64w_81).
- [The Pollock B3 residual first-gap calculation](../05-knowledge/results/pollock_b3_residual_stability_and_first_gap_20261210.md) separates the rigid zero-defect phase from the first positive defect. Here the analogous exact barrier is 81, not the smaller visible digit 64.

The signed-return transfer does not bound the density at the single pinned phase in Principia, nor does it decide whether an infinite positive integer orbit stays in the partial subsystem. The next test is to attach residue and endpoint marks without letting this carry closure average away the pin.

## Exact modular boundary at every moment

[Euler's q=41 comparison](https://github.com/eliottcassidy2000/math/blob/4a60326b9ca41d6de10266c07d8e3084f13bab92/research/principia-zero-trace-carry-moment-resonance-32-41.md) persists at every q. Equality modulo 81^L requires that the right-to-left carry computation remain integral for all L digits, but permits *any* terminal carry b_-1: telescoping gives integer difference 81^L b_-1. Thus the modular count is (M^L 1)_0. All states are reachable from zero and can return to zero, and there is a loop at zero, so M is primitive. The modular and integer counts have identical exponential growth for every fixed q, and their ratio tends to the sum of the positive left Perron vector divided by its zero-state coordinate. The ratio is strictly larger than one as soon as K>0. With the ordinary digit-sum constraint of [Riemann's modular comparison](https://github.com/eliottcassidy2000/math/blob/51d350324c9cf97b945650dcc3b0844cb7d330c9/research/riemann-principia-carry-equal-digit-sum-boundary-177.md), the telescoping sum is instead 81 b_-1 + 17 times the sum of the internal carries. For b_-1=0 this is exactly the signed occupation statistic above. Consequently integer and modular closure have distinct boundary vectors even when their transfer has the same Perron rate.
