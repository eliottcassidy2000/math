# One retained sheet direction gives an exact overpartition bijection

The [bounded-core classification](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md) finds oriented discrepancy counts 1,2,4,8,14 through normalized degree four. These are the first [overpartition numbers](https://lovejoy.perso.math.cnrs.fr/overpartitions-RAMA.pdf#page=1). The match extends to all degrees when there is only one sheet prime, and to every budget K having at most one sheet prime at most K.

Let S be a nonempty set of distinct sheet primes, P their product, H=2^(|S|−1)P. The degree of a discrepancy means its *minimum realizable degree* via common padding. Count orientation (swapping the inputs negates a discrepancy). For every real K>=1 with at most one sheet prime <=K, the oriented discrepancies of normalized degree <=K are in an explicit weight-preserving bijection with overpartitions of integers <=K. In particular no fractional normalized degree occurs in this range, and the number at each positive integer n up to global sign is half the overpartition number at n.

## From an actual transport budget to independent signed parts

First consider S={p}, with any budget. Factor j=b p^e, with p not dividing b. The chain weights have the form w_(bp^e)=b p A_e, where A_e is integral, divisible by p^max(e−1,0), and the sum over e is zero. Define outgoing prefixes Z_e=sum_{h<=e} A_h. The tail after e consists of terms divisible by p^e, so Z_e is divisible by p^e. Conversely every finite sequence Z_e=p^e c_(bp^e), with c integers, is legal as line data: take A_e=Z_e−Z_(e−1), with incoming boundary Z_(-1)=0. It satisfies all divisibilities, zero total and finite support. The indices bp^e run through the positive integers once.

By the [exact padding norm](https://github.com/eliottcassidy2000/math/blob/eb2ef272f58769e56e46363ae4b3f1c4391fa0e0/research/mixed_prime_exact_common_padding_cost_20261214.md), the normalized cost of a chain is b times the sum of the absolute values of its outgoing prefixes. Indeed the contribution per site is half the incoming-plus-outgoing absolute prefix sum, and each prefix is counted twice. Thus d_min/H=sum_j j |c_j|. The absolute value is the part multiplicity, and the sign is the choice of whether to overline its first occurrence. Conversely the overpartition gives the signed prefixes, then the discrepancy, then the unique minimal common padding. The generating series is therefore

    product_(j>=1) (1+q^j)/(1−q^j).

The result prices exact winding, not raw positive mass. It also distinguishes two layers of sign: a local sign is attached to each *occupied part size*; reversing the two base inputs reverses every local sign at once.

## Upgrade to a finite budget in a larger bank

For d_min/H<=K, the bounded-core theorem removes every sheet prime >K as a forced alternating binary factor. If one prime p remains, the preceding proof applies in each retained block. The excluded prime divisibility on its prime-free index b is automatic for an occupied part <=K. All recovered overpartitions extend by the forced binary factors, with no change in normalized cost. If no prime remains, assign one signed amplitude c_b on each prime-free block, whose cost is b|c_b|; again every occupied part <=K is allowed. Thus the two cases give exactly the same bijection.

For example, for sheets {2,7,11}, the first six oriented counts are 2,4,8,14,24,40. This explains structurally why keeping one small prime cannot change the no-small-prime census. With two small primes, the sitewise maximum of prefix costs couples the directions; the proof makes no assertion that the overpartition law continues there.
