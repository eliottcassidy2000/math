# Exact power sensors: support, address, orientation

Generalize the earlier [fourth-power Collatz decoder](https://github.com/eliottcassidy2000/math/commit/1fffe54158e12a4e90c68380aa86eede69471c16). This concerns a power as an operation on an input, not the sparse-sampling role of four in the [GRH note](IRREGULAR-MESH.md).

## Full support sensor for any exponent

The largest modulus \(M_m\) for which every \(x^m\bmod M_m\) is an idempotent has the following local exponents. For odd \(p\), it includes \(p\) exactly when \(p-1\mid m\), with exponent \(\min(m,1+v_p(m))\). For \(p=2\), the exponent is 1 if \(m\) is odd and \(\min(m,2+v_2(m))\) otherwise. Indeed the nonunits require exponent at most \(m\) (use \(x=p\)), while idempotency on units means exactly that the exponent of the unit group divides \(m\). For odd prime powers the unit group is cyclic; at \(2^e\) its exponent is \(2^{e-2}\) for \(e\ge3\), with the usual groups at 2 and 4. CRT then gives the entire image: a bit at each eligible prime, saying whether or not it divides the input. Every bit pattern occurs by CRT.

Thus \(M_2=12\), \(M_4=240\); four is the first exponent adding the 5-support bit. It does not read the orientation of the Collatz address.

## Sharp address precision for an arbitrary power

For \(k\ge2\), the least \(L\) for which \(x^m\bmod2^L\) determines \(x\bmod2^k\) for all integer inputs (up to sign for even \(m\)) is
\[
 L=m(k-1)+1 .
\]
For \(m\) even, marking the odd part modulo 4 recovers the signed address at the same precision; this cannot reduce the worst-case precision. For odd \(m\) no marker is needed. Thus squaring has exact full-input cost \(2k-1\), versus \(4k-3\) for fourth powers. Four is needed for the larger support alphabet, not for the most economical dyadic inverse.

To show sufficiency, a zero sensor at that precision forces \(v_2(x)\ge k\). Otherwise it determines \(a=v_2(x)<k\); strip the known \(2^{ma}\) and read the odd part at precision \(m(k-a-1)+1\). For odd exponent the valuation of the difference of powers of two odd units is \(v_2(x-y)\). For even exponent it is
\[
 \max\{v_2(x-y),v_2(x+y)\}+v_2(m),
\]
with equality of units up to sign interpreted in the obvious limiting sense. This follows from the elementary factorization for even exponents (or LTE). With \(t=k-a\ge3\), the precision \(m(t-1)+1\) is at least \(t+v_2(m)\); at \(t=1,2\) there is only one signless unit class. The sign marker resolves the two orientations whenever they differ mod \(2^t\). Sharpness comes from \(2^{k-1}\) and \(2^k\), which collide one precision lower even with the same marker.

For odd inputs and \(k\ge3\), the required precision alone drops to exactly \(k+v_2(m)\) for even exponents (or \(k\) for odd), by the same factorization and a pair \(1,1+2^{k-1}\) witnessing the loss. This puts the old fourth-power \(k+2\) precision on one general law. Each oriented \(k\)-bit address still predicts the next \(k\) shortcut choices by the previously established parity-word bijection; no fixed precision predicts an infinite orbit.

The three meanings of “four” now separate cleanly: it is the first symmetric exponent seeing the 5-support bit, it is the maximal regular cutoff exponent for the earlier first-order Mellin transfer, and four summands of fourth powers have an [exact but insufficient local filter](FOUR-SUMS.md). In each case the correct statement depends on which data the next operation requires.
