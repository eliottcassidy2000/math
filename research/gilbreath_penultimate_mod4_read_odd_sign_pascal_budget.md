# The penultimate rail's extra mod-four bit is an exact odd-sign checksum

**PROVED for any integer half-gap tape.** The [first-charge gate](https://github.com/eliottcassidy2000/math/blob/097c93e4b9bf3cddb8136f12e594defca1148e8c/research/gilbreath_penultimate_rail_sharp_first_charge_and_prime_label_screen.md) can exclude a penultimate move using parity colors; the [mod-four rail test](https://github.com/eliottcassidy2000/math/blob/e42d03a77ba81edc083039be5d9142006ad8612b/research/gilbreath_first_penultimate_rail_charge_and_mod8_screen_20261215.md) distinguishes plus from the first positive subtraction if an actual residue is supplied. Here is an exact description of the extra comparison data needed for that residue, without pretending it follows from parity alone.

Let h_i be raw integer half-gaps and let F_j(i) be their folded array with F_0=h. Put D=1−S, where S shifts an index one place to the right. Define b_j(i) in {0,1} to be 1 exactly when F_j(i)<F_j(i+1) and F_j(i),F_j(i+1) have opposite parity. Then
```
F_t(i) = (D^t h)_i
       + 2 Σ_(j=0..t−1) Σ_(a submask of t−1−j) b_j(i+a)   mod 4.
```
Only the parity of the two sums of b is needed, so each selected cell of equal incoming parities can be skipped automatically.

**Proof.** If a=F_j(i)−F_j(i+1), its absolute value is a when a>=0 and a−2a otherwise. The correction is zero mod 4 for even a and is 2 mod 4 exactly at negative odd a. This is F_(j+1)=D F_j+2b_j modulo 4. Expand the inhomogeneous recursion, and use the binary Pascal submask formula only on the multiple of 2. The masks that can need a comparison are therefore known from Rule 90 before actual signs are queried. There is no assumption that all resulting bits are independently attainable on increasing or prime tapes.

## Three prime labels at Mersenne folded depth, plus the checksum

On the odd-prime tail put u_i=(p_i−1)/2 as an **integer**. Then h_i=u_(i+1)−u_i=−D u_i. If t=2^m−1 and m>=1, the ordinary linear term in the displayed residue formula needs just three prime labels modulo 8:
```
(D^t h)_i = −u_i − 2u_(i+2^(m−1)) − u_(i+2^m)  mod 4.
```
Indeed the interior coefficient binom(2^m,j) has valuation m−v_2(j): write it as (2^m/j)binom(2^m−1,j−1) and use that the latter binomial is odd. Only the midpoint has valuation 1 and all other interior coefficients vanish mod 4. Signs cannot change the term 2 at the midpoint. The initial possible comparison bank has exactly 3^m−2^m cells before eliminating the equal-parity cases, from summing 2^popcount(n) over 0<=n<=2^m−2. This replaces the mod-four problem by three endpoint/midpoint phase reads and one explicit parity of comparison data. It is not a count of the fewest independent observations for actual prime data; selected signs may still be costly to obtain.

Even an exact match of all mod-four rail reads through a point only answers the corresponding legal branch test in the established pinned-wall model. This does not predict those signs or the next wall value. The same distinction appears in [the Lucas split read bank](https://github.com/eliottcassidy2000/abstract-structures/commit/a6badffd7b313a60e1652166e2d778dd2d59f34a): keeping an explicit checksum across a projection is different from assuming that the projection determines it.
