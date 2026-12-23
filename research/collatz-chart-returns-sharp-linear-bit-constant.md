# Sharp linear bit constant for Collatz chart returns on the (1,2) rail

This strengthens the [linear-height return theorem](https://github.com/eliottcassidy2000/math/commit/9a203c0ddd7dff0484d54d16861e238eb290770f) from Theta(R) to an exact leading coefficient, for one fixed chart and one fixed starting odd residue.

Write x_i+5=(9/8)^i(x_0+5) for a realized run of J packets with valuations (1,2). Keep the low bits and fuel as in the rail construction. Split the fixed odd modulus as 3^v M0; impose x_i ≡ −5 modulo 3^v. On M0 fix the starting residue z0. Suppose the target odd residue z is reachable, and let L be the least positive period of z0+5 under multiplication by 9/8 mod M0. Times giving target z are exactly one class mod L (use the orbit period, which may be less than ord_M0(9/8)).

Impose a bit-length phase modulo K and a fixed mantissa interval (a,b) inside [1,2), with logarithmic width w=log₂(b/a)>0. Then among the first J+1 endpoints, the count of chart hits is

    [w/(KL)] J + o(J),

uniformly in starting height and phase as J→∞ on realized rails. To see this, take the allowed class mod L. The phases of log₂(x_i+5) mod K there are a rotation with irrational increment L log₂(9/8)/K. Its discrepancy on a fixed arc tends to zero uniformly in the initial phase: geometric sums give a uniform o(N) bound on each nonzero Fourier mode, and continuous upper/lower approximations to the arc transfer the conclusion. This is the classical [Weyl criterion](https://doi.org/10.1007/BF01475864). For actual x_i rather than x_i+5, the log displacement tends uniformly to zero: integrality after J packets forces 8^J | x_0+5 and hence x_i≥8^J−5. Use fixed arcs of slightly larger/smaller widths and send the enlargement to zero. Thus even seeds chosen adaptively for each horizon cannot beat the leading frequency.

Consequently the least seed bit length to realize R hits on this marked rail is

    (3KL/w) R + o(R).

Lower bound: R hits require J≥(KL/w)R−o(R), and 8^J|(x_0+5) forces at least 3J−O(1) bits. Upper bound: choose J just larger than (KL/w)R by any fixed relative margin. In x_0=8^Jm−5 choose positive m in the fixed-size CRT residue class for the low bits, ternary part and z0. The least positive lift, or one translate, bounds m independently of J. This realizes the full run using 3J+O(1) bits; the uniform frequency guarantees at least R hits. Send the relative margin to zero. Counting returns instead of checkpoints changes R by at most one.

For the named mod-35 residue 1, low byte 251, leading prefix 101 and shell phase 1 mod 3, L=12 and w=log₂(6/5). The limiting cost is 108/log₂(6/5)=410.5926738… seed bits per hit. One can use the full prefix interval [5/4,3/2); endpoint inclusion has no effect on the uniform frequency. The construction is bounded-horizon, not a divergent integer orbit.

## Archive bridges
- [Deep cubic shell phases](https://github.com/eliottcassidy2000/math/commit/02543e9e0b22efe1f84eade5d5628e2d54db3166): the normalized shell coordinate, not the absolute size, has a uniform hitting law.
- [Signed prime-power return clock](https://github.com/eliottcassidy2000/math/commit/4d15f00c7c8c4655d002ddc364b6aca8e6d4d6ed): here the arithmetic checkpoint spacing is the actual orbit period of the marked point.
- [Farey chamber law](https://github.com/eliottcassidy2000/math/commit/b3313415b4cf8b601f1d21a80747906a0f92697e): widening/shrinking the chamber separates the phase measure from reports at its unstable endpoints.
