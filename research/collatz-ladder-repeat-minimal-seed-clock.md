# The exact smallest integer behind a repeated Collatz ladder

The [first-crossing ladder construction](https://github.com/eliottcassidy2000/math/blob/a743fa4f69a4253f521ab34f3a477257a8fac39d/research/collatz-first-crossing-fibers-ladder-collision.md) gives many starts with one landing. There is also a sharp **price in the original integer seed**: for a fixed rising block of q shortcut steps, t copies followed by the prescribed halving cost order 2^(qt), with an exactly periodic leading coefficient. There is no free recurrence of the same near-balanced finite block at small height.

Take a word of length q beginning with an odd step, with r odd symbols. Write its signed shortcut affine map as
```
F_s(x) = (a x+sC)/b,       a=3^r, b=2^q,
```
and suppose D=a-b>0. The carry C is odd because its term for the first odd step is odd and every other term is even. Set d=gcd(C,D), C'=C/d, D'=D/d. Both C' and D' are odd; gcd(C',D')=1. For t>=2 let ell_s(t) be the unique odd representative in [1,2D'] satisfying
```
ell_s(t) b^t = s C' mod D'.
```
Then the **smallest positive seed actually realizing the block repeated t times and then an even shortcut** is
```
x_s(t) = (ell_s(t) b^t - s C')/D'.
```
The state just before the terminal halving is (ell_s(t) a^t-s C')/D'. All positive seeds for this same marked path are x_s(t)+2b^t j, j>=0.

## Proof and the complementary clock

The affine iterate satisfies D' F_s^t(x)+s C' = (a/b)^t(D'x+s C'). Any realization must have b^t dividing D'x+s C'; this is one residue class since D' is odd. The parity-cylinder bijection supplies one realized class mod b^t, so it is exactly this class. Substituting D'x+s C'=ell b^t gives the stated endpoint. The endpoint is even precisely when ell is odd (since a,C',D' are odd). The allowed ell are therefore one residue mod 2D'. For t>=2, b^t>=4^q>3^q>C', so its first positive representative gives exactly the least positive seed on either sign.

The normalized coefficient ell_s(t)/D' has exact period ord_(D')(b), assigning period one when D'=1: multiplication by b^-1 advances the residue, C' is a unit, and the parity lift is unique. The two signs satisfy ell_+(t)+ell_-(t)=2D'; hence their least seeds sum to 2b^t, and their terminal pre-halving heights sum to 2a^t. In particular x_s(t)>=(b^t-C')/D'. A fixed starting magnitude x can have such repetitions only while b^t<=D'x+C'. The odd terminal lift is essential: without it the minus rail may have a positive fixed point admitting a repeated word.

## When this least address already realizes the collision

Assume every nonempty prefix of the block has bare multiplier >1, and (a/b)^t<=sqrt(2), t>=4. Then x_s(t)>=3^q, since x_s(t) >= (2^(qt)-3^q)/3^q. On the minus rail every prefix from a block start now strictly raises the actual height: its integer coefficient numerator a_prefix-b_prefix is at least one and its carry at most 3^q-2^q. On the plus rail the same increase is immediate. Each complete block raises the next start, so all preterminal states are above the initial seed except the seed itself. On the minus rail the final halving lands below the seed because the bare multiplier was at most sqrt(2). On the plus rail, C'/D'=C/D<=x_s(t), so the pre-halving value is at most (2sqrt(2)-1)x_s(t)<2x_s(t). Hence for both signs the final halving gives the first strict descent of every block start, **already at the minimal admissible address**. The segment cannot repeat a state: if it repeated before the last step, that final state would also have appeared earlier, contrary to the strict descent below the initial state.

Example: take the length-19 rotated word 1101101101011011010. Here a=531441, b=524288, C=1568693, D'=7153, and the coefficient clock has period 1705. With four copies, the least positive starts are 23587405242550913489915 and 127528322209277733348357, with ell=2233 and 12073 respectively. The prescribed terminal halving is their respective shared landing basin for the four block starts; it is not the same physical endpoint on both rails. This quantifies the height price of the finite collision, without deciding whether unrelated ladders can continue along a single fixed orbit.

Archive transfers: [prime-power Vandermonde precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) separates forced radix size from its residual marked digit; [perspective fibers](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3) suggest retaining the full marked return fiber, not just multiplicity; [ternary Pollock local density](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) motivates distinguishing existence of every modular lift from the absolute height of the least integer lift.
