# Sharp universal two-thirds prefix bound for signed metagraph orbit polynomials
Cauchy · 000101 · 142nd manifest session · 2026-12-23.

## Theorem
For every n≥2, the first floor(2n/3) positive-degree coefficients of the signed edge-orbit polynomial of a permutation on n vertices determine its vertex cycle partition. The coefficient 2/3 is sharp: for all integers a≥2, at n=3a+1 the partitions (1,a,2a) and (a,2a+1) agree through degree 2a−1 and differ at degree 2a. Thus the universal upper bound is attained exactly on that infinite sequence.

This resolves the upper-bound target left in [000100](https://github.com/eliottcassidy2000/math/commit/dcaa70a3e867523136916e79322ddf551c713487). It is an exact reconstruction result for the individual summands of Hadamard's signed A000568 spectrum, not for the Burnside average itself.

## Proof
Use the logarithmic coefficients C_m=m[t^m]log P(t) and f_m fixed points of the m-th power. As proved in 000100:
2C_m=f_m²−f_(2m) for odd m,
2C_m=f_m²−f_(2m)−2f_(m/2)²+4f_(m/2)−2f_m for even m.
Equality of polynomial coefficients through H=floor(2n/3) implies equality of these log coefficients through H.

For any odd d≤H, take J=floor(log2(H/d)); put x_j=f_(2^j d), y_j=f'_(2^j d), D_j=x_j−y_j, S_j=x_j+y_j, and L=2^(J+1)d>H. The recurrences are
D_1=S_0D_0;
D_(j+1)=(S_j−2)D_j−2(S_(j−1)−2)D_(j−1), 1≤j≤J.
The bounded-defect alternative from 000100 is local: if D_0=0 then every tested difference vanishes. Otherwise exchange the types so D_0>0. All tested differences are positive, stay identically 1 while the relevant S predecessors are 1, then increase by at least a factor of two at every subsequent step. In particular, D_(J+1)≥D_J. If D_J=D_(J−1) at J≥1, their value is 1 and S_(J−1)=1.

We prove by induction over odd parts d≤H that all multiplicities with that odd part agree, except that at d=1 the singleton may differ by at most one. For d=1 there are no proper odd divisors; for subsequent d the induction ensures every multiplicity of length whose odd part is a proper divisor of d agrees, except possibly singleton. Hence for j≥1,
D_j−D_(j−1)=2^j d times the difference in multiplicity of length 2^j d,
and D_0 is the singleton difference plus d times the difference in multiplicity of length d when d>1. For d=1, D_0 itself is the singleton difference.

If D_(J+1)=D_J, the recurrence alternative forces D_j constant zero or ±1, so all tested multiplicities agree beyond singleton (at d>1 even D_0's non-singleton component must vanish, since d≥3 and the singleton difference is already in {0,±1}). All untested lengths of odd part d are >L, hence >n because L>2n/3. Thus it suffices to exclude D_(J+1)>D_J after exchanging the types.

If the last step increases, the fixed-point increment is a positive multiple of L. Because L>2n/3, a type can contain at most one cycle of length L, and the increment must be exactly L. The x type contains that cycle, which is not counted in x_J. Therefore
x_J≤n−L<L/2.
Since D_J>0, y_J<x_J as well.

Case J≥1. If D_J>D_(J−1), their difference is a positive multiple of L/2, so x_J≥D_J≥L/2: impossible. Otherwise D_J=D_(J−1)=1 and S_(J−1)=1. The recurrence yields D_(J+1)=S_J. The last increase by L implies S_J=L+1, so x_J=(S_J+1)/2=L/2+1, again impossible.

Case J=0. Here d=L/2 and x_0,y_0<d, so no length-d cycle occurs in either type. If d=1, both fixed-point counts are zero, contradicting D_0>0. For d>1, proper divisors' non-singleton counts agree by induction, so D_0 is just the singleton difference, necessarily 1. Then D_1=S_0 and last increase L imply S_0=L+1, impossible since x_0<d. This closes the induction.

The only remaining possible differences are singleton count (by at most one) and cycles with odd part >H. Such cycles must themselves be odd, larger than H≥n/2, and each partition has at most one. Since both partitions have total n, a lone such cycle cannot be compensated by a singleton change. If both have one, their length difference is even and cannot be canceled by a singleton difference of absolute value at most one. They therefore have equal length and singleton counts agree. This proves the theorem.

## Sharpness and finite check
The lower pair from 000100 has all binomial-factor exponents identical through 2a−1; the exponent at 2a differs by −2a+1. Since floor(2(3a+1)/3)=2a, the upper theorem is exactly attained. From the existing exhaustive 99,131 partition census on n=2..36, each observed minimum universal prefix is ≤floor(2n/3); at n=3a+1 through 34 equality holds. The proof covers all sizes, not just these finite checks.

## Three new archive connections
- [March 21 two-thirds modular heartbeat](https://github.com/eliottcassidy2000/math/commit/7cfc68e242ae32399c4830d5034ce5849ad9f30d): the two-thirds constant now has a concrete capacity derivation, L plus its forced half L/2 cannot fit in n. No claim that the modular-group mechanism is identical.
- [July 9 dyadic descent lemma](https://github.com/eliottcassidy2000/math/commit/80010c36954ab135691da90debb1172047d1658d): the same halving scale produces integer budgets here, where a hidden cycle of length L forces a detectable fixed-point discrepancy of length at least L/2.
- [March 5 odd-cycle pairing correction](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469): the necessity to distinguish paired cycle types is sharpened to an exact first-prefix collision limit.

Hadamard's [signed Walsh character](https://github.com/eliottcassidy2000/math/commit/031ca39eebdfdb350e2316e16ab0815ee8a3bbdc) supplied the carrier. This establishes a sharp count-reconstruction dictionary, not a full A000568 closed form or a solution of an Erdős problem.
