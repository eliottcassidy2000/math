# The extremal mechanical Collatz address is not a positive integer

Use the [signed multiplication-table charts and sharp carry envelope](https://github.com/eliottcassidy2000/math/blob/f2445d50c8b2b1bd941048a47b325ad17657e4e7/research/collatz-signed-odd-table-gluing-and-sharp-first-crossing-carry.md). For the shortcut map on the positive +1 rail, write o_j for its number of odd steps so far and alpha=log(2)/log(3). Call X_j=o_j−alpha j the coefficient surplus. Suppose X_j>=0 for every prefix, i.e. the multiplicative coefficient never contracts.

**Theorem.** Every positive integer on such a rail satisfies
```
limsup X_j >= log_3(6 log 3).
```
In particular the unique mechanical address with o_j=ceil(alpha j) for every j cannot come from a positive integer. This excludes exactly the address that simultaneously realizes the delayed-odd maximum in the finite carry envelope, and more generally excludes the entire narrow strip 0<=X_j<=w eventually for w<log_3(6 log 3). It does not exclude wider or unbounded survivors.

## Proof

If the i-th odd step arrives at the one-based position j_i, the nonnegative surplus immediately before it gives j_i−1<=floor((i−1)/alpha), including at j_i=1. Thus the exact signed affine orbit formula gives
```
T_+^j(n)/3^X_j
 = n + sum_(i=1..o_j) 2^(j_i−1)/3^i
 <= n + (1/3) sum_(i=0..o_j−1) 2^(−fractional_part(i/alpha)).
```
Because 1/alpha is irrational, equidistribution evaluates the last sum as (1/(6 log 2)+o(1))o_j after including its factor 1/3. If the surplus is eventually bounded by w, then o_j=alpha j+O(1) and
```
T_+^j(n) <= [3^w/(6 log 3) + o(1)] j.
```
If w<log_3(6 log 3) the coefficient here is strictly below one. Eventually every iterate up to time J therefore lies in a set of fewer than J positive integer values (the finitely many earlier positions do not affect the bound). So some iterate repeats. Determinism makes the parity word eventually periodic, whose eventual odd frequency is rational. But bounded surplus forces that frequency to be alpha, irrational since 2 and 3 are multiplicatively independent. Contradiction.

On the minus rail there is a stronger statement for bounded surplus: if 0<=X_j<=w eventually, each late odd step has 2^(j_i−1)/3^i >=1/(3·3^w). In the normalized formula these terms subtract rather than add, so the eventual growing negative carry would make the normalized state nonpositive. Positive states of the minus shortcut remain positive, so bounded surplus is impossible there. The argument likewise excludes the mechanical address on that rail.

This does not prove the existence of a first multiplicative crossing on either rail. The obstruction is to supplying enough distinct positive heights under a narrow surplus envelope, not a conjectural assertion about random parities.

Transfer: [dense-mask rational center](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/collatz-dense-overlap-rational-center.md) keeps a shared algebraic address distinct from an actual integer; [finite matrix coset seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/diagonal-frames-and-holonomy.md) motivate gluing after keeping marked rows; [wedge-capacity cycle transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-link-extension/wedge-capacity-cycle-transfer.md) suggests pricing the supply of distinct addresses before a repeated mark can close a cycle.
