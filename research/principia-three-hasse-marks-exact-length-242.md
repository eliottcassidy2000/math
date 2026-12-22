# Three Hasse marks: 242 digits is exact at moment 41,793

The [integral exclusion at length 241](https://github.com/eliottcassidy2000/math/blob/5d1747f1e68d44ab59c254283fa6c68b5145e705/research/principia-three-hasse-marks-integral-length-lower-242.md) is sharp. At the critical moment 41,793, the [signed carry problem](https://github.com/eliottcassidy2000/math/blob/b9b8e23a4b9c5b5058ffd1ffcde828ba87657307/research/principia-all-hasse-marks-exact-resonance.md) has a three-mark modular-only collision at length 242. This is a finite certificate on unrestricted words, not a statement about Principia's pinned phase or actual orbit selection.

## Exact witness

Let y be the reverse-ordered carries with first entry 4913 and last entry 0, and let e[j]=81*y[j]-64*y[j+1]. Then the sum of the digits, their indexed sum, and their second Hasse moment are all zero. The weighted sum equals 4913*81^242, so it vanishes modulo 81^242 but is not zero over the integers. The cap 83586=2*41793 makes all differences realizable independently by two collections of 41793 signed digits.

```python
from math import comb
y=[4913,4912,4911,4910,4909,4907,4905,4902,4899,4895,4890,4883,4875,4864,4850,4833,4811,4783,4748,4704,4648,4577,4487,4373,4229,4047,3816,3524,3155,2688,2096,1347,399,-801,-2319,-4241,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4913,-4912,-4911,-4910,-4909,-4907,-4905,-4903,-4900,-4896,-4891,-4885,-4877,-4867,-4854,-4838,-4818,-4793,-4761,-4720,-4668,-4602,-4519,-4468,-4373,-4229,-4047,-3816,-3524,-3155,-2688,-2096,-1347,-399,801,2319,4241,4901,4898,4894,4889,4882,4873,4862,4848,4830,4807,4779,4744,4701,4730,4748,4745,4761,4754,4765,4758,4768,4766,4769,4770,4771,4772,4771,4773,4773,4772,4773,4773,4773,4774,4774,4774,4774,4774,4774,4774,4774,4774,4774,4774,4774,4774,4774,4774,4774,4774,4774,4774,4773,4772,4771,4770,4767,4765,4762,4759,4754,4749,4741,4733,4721,4707,4688,4664,4635,4597,4549,4488,4412,4316,4193,4038,3841,3592,3278,2879,2375,1738,931,-87,-1217,-2557,-4254,-4913,-4913,-4912,-4911,-4910,-4909,-4908,-4906,-4904,-4901,-4898,-4893,-4887,-4880,-4871,-4859,-4844,-4825,-4801,-4771,-4733,-4685,-4624,-4547,-4449,-4325,-4168,-3970,-3719,-3401,-2999,-2490,-1846,-1031,0]
L,q=242,41793
assert len(y)==L+1 and (y[0],y[-1])==(4913,0)
assert [sum(comb(j,k)*u for j,u in enumerate(y)) for k in range(3)]==[-18496,88128,-419904]
e=[81*u-64*v for u,v in zip(y,y[1:])]
assert max(map(abs,e))==2*q
assert [sum(comb(j,k)*u for j,u in enumerate(e)) for k in range(3)]==[0,0,0]
assert sum(u*81**(L-1-j)*64**j for j,u in enumerate(e))==4913*81**L
```

## How the witness was found

Integer carry paths optimizing a quadratic weight were computed by dynamic programming; the predecessor interval is contiguous, so sliding-window maxima find the best path at each stage. A convex blend of four paths matched the desired moment vector before rounding. Rounding and enforcing the local digit cap disturbed all three marks. Repair first the sum by raising single legal coordinates, then the first moment by exchanges (-1,+1) with zero sum while tracking the second moment. This left a second-moment discrepancy of 65. Finally use (1,-2,1) on the three carry sites (132,140,148), followed by the same packet at (133,134,135). Their second Hasse increments are 8²=64 and 1²=1; both preserve the first two marks and both pass the digit cap. The deterministic witness checks, not convergence of a search or any no-gap assertion, certify sharpness.

Three archive connections:
- The [rooted four-tournament cubic filter](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cubic_filter_rooted_tournament_prime_sandwich_20261209.md) suggests separating cancellation orders rather than mixing them into a single statistic. Here the last two repairs are pure order-two differences after the lower marks have been paid.
- The [port-indexed Gram and Pell response](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/port_gram_tournament_pell_reciprocity_20261209.md) suggests keeping the named endpoints of each move; here its actual spacing determines the quadratic correction 64 or 1.
- The [marked magic-square rank boundary](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/magic_square_rank_cutoff_cubic_ternary_27_20261209.md) motivates checking the marked integral witness after a real linear calculation. Here a real blend locates a candidate, but only the integer arithmetic certifies the three vanishing tests and the nonzero boundary.
