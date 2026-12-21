# Exact quotient cooling in a silent Gilbreath driver collar

[Shiu's zero collars](erdos-gilbreath-shiu-zero-driver-collars-exact-prime-ending-kernel.md) rule out a fixed lower bound on the number of odd drivers, and [the lacunary constructions](https://github.com/eliottcassidy2000/abstract-structures/blob/d5145a8774e13fd8608b23e54c7e88b163ebf936/abstract-concepts/gilbreath-lacunary-prime-cones-zero-parity-and-height.md) rule out assuming all such collars are already small. But a silent driver need not act as identity when the incoming integer is still large. There is an exact replacement test on the quotient above the silent digits.

## Centered quotient transport

Fix q≥3 and assume a block of drivers is d_i=q b_i with b_i nonnegative integers. Suppose the incoming value is x≥0 with distance r<q/2 from qZ. Decompose it uniquely as x=q u+e, u the nearest integer to x/q, where |e|=r and u≥0. A fold x↦|x−q b| transports the data by
```
u' = |u−b|,
e' = sign(u−b)e  if u≠b,    e'=|e| if u=b.
```
Indeed q(u−b) dominates e when nonzero. This keeps the *same* distance r with no carry ambiguity, and propagates the quotient by ordinary absolute differences. The statement excludes the midpoint case r=q/2. The entire silent block is therefore an exact quotient fold, not an independence heuristic. A necessary condition for the output to be at most one is r≤1. For r≤1 and q≥3 it is also necessary and sufficient that the final quotient be zero.

If instead every raw half-gap in the relevant dependency cone belongs to qZ, all cells belong to qZ and the entire cone may be divided by q first. In this special case the parity of each quotient driver is exactly the binary Pascal transform of the top bits (a_i/q mod 2), read directly from a_i mod 2q. Divisibility of just the selected drivers does **not** justify computing their quotient bits from that raw read: the division of all their ancestors is what proves this shortcut.

## A sharp replacement for binary cooling

For a tail where b_i∈{0,1}, let n be the number of ones. An incoming quotient u has exact final value
```
max(u−n, (u−n) mod 2)      (residue taken in {0,1}).
```
This follows by decrementing to zero and thereafter toggling 0 and 1; zero drivers never act. Thus the silent collar certifies an output at most one **iff** r≤1, n≥u, and n≡u mod 2. If only a nonempty step-two interval of candidate quotients is known, replace u in the inequality by its largest allowed value and use its known parity in the congruence. This is necessary and sufficient uniformly over that interval. In particular, the residue of the incoming integer mod 2q gives both its centered remainder and quotient parity away from the excluded midpoint. Merely knowing x mod q does not give the parity needed for the last toggle.

Example: the four drivers (8,8,8,8) have zero original parity. Starting at 33, the exact fold is 33→25→17→9→1. Starting at 25, the same four drivers finish at 7; on the quotient this is the difference between parity 0 and parity 1. This illustrates the test on an integer tape, not on a consecutive-prime witness.

This replaces the ordinary post-reset parity count in a precisely scoped case. A prime-side proof would still need a moving certificate for the *quotient* cap and reset, as well as the residue of the incoming value at the actual boundary. The same lacunary examples show that (b_i) cannot be assumed binary at any fixed absolute depth. The benefit is separating an exact congruence obstruction (the centered residue) from real-size cooling even when every original driver bit reads zero.
