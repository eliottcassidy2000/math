# Separate the arithmetic wheel clock from the persistent Pascal clock

**Proved for a marked periodic row already in the alphabet {0,H}.** This factors the orbit in [Hadamard's 28-gap, displacement-210 tape](https://github.com/eliottcassidy2000/math/commit/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e). It does not assume every wheel-admissible row enters a two-valued alphabet. The seam atlas distinguishes [exact dyadic dilation](https://github.com/eliottcassidy2000/abstract-structures/blob/d370f472d1e3d53477ce75fa5ca058228a1a7803/concepts/cross-fold-seams/figurate-zero-grid-gilbreath-pulse.md), [signed wheel clocks](https://github.com/eliottcassidy2000/math/commit/1607276d7bd3d5a938d8f38fa3252a8bee9c06e5), and [weighted Pascal parity guards](https://github.com/eliottcassidy2000/math/commit/ae6f94d705a0ba7fbc0b485aa21986b3bf5bedac); none alone measures this stable orbit.

## What survives

Divide by H; the row updates by A=1+S, with S the cyclic neighbor shift. For width n=Lm, with L a power of 2 and m odd, set
```
P = 1+S^L+S^(2L)+...+S^((m−1)L).
```
It XORs the m entries of a phase modulo L and repeats the resulting L-cell tape. It is a projector since m is odd and commutes with A. On its image A^L=1+S^L=0. On ker P, A is invertible: a vector killed by A is constant, which is fixed by P. Thus the eventual periodic component of v is exactly (1+P)v, and the transient is Pv. **A row can be mixed and still become zero: this happens precisely when it is spatially L-periodic.** Exactly 2^L width-n inputs do so, all within L steps.

An observer at one named column reads precisely n−L bits to recover an arbitrary stable component from consecutive times. Necessity is its dimension n−L. For sufficiency, ker P satisfies the monic polynomial Σ_(j=0)^(m−1) (1+A)^(Lj) of degree n−L, with constant term 1. If the first n−L scalar reads vanish, the recurrence forces them all to vanish; the first n ordinary reads at that column recover an arbitrary tape by the unit triangular matrix C(t,j) mod 2. Starting in the stable component is essential when claiming that shortened budget.

## Why the 28 is exact without orbit enumeration

When the odd part is 7, (1+S)^7+1 = S(1+S+...+S^6). On ker P, S and 1+S are units, so for every dyadic r, A^(7r) fixes a vector exactly when S^(7r) does. No nonzero stable vector has pure dyadic time or spatial period: the time condition A^r+1=S^r would kill a nonzero vector by a unit, while the spatial condition puts it in im P. Hence nonzero stable time and spatial periods are identical here.

For the pinned 28-gap witness, the second absolute row divided by 3 is `1010000000000000000000100010`. Its dyadic component is `1010` repeated, killed in exactly two updates. The stable component is `0000101010101010101010001000`, with spatial period 28, hence time period 28 beginning at absolute depth 4. The exact distribution over the **stable** width-28 states is:
```
period 1 :           1
period 7 :          63
period 14:       4,032
period 28:  16,773,120
```
Indeed a stable tape whose spatial period divides 7r (r=1,2,4) has dimension 6r: the phase XOR within the shorter period has r independent constraints and repeating a block 4/r times preserves the corresponding phase constraints of the stable component (stride 4 permutes the seven residues within each phase mod r). A scalar trace of the specific stable tape also has least period 28, since a named column's infinite trace is injective.

## The extra prime kills arithmetic, not that linear mode

The same fixed 28-gap motif advances by 210 per lap, hence traverses all 11 lap phases modulo 11. Cycling the 308 individual vertex positions and deleting the 28 multiples of 11 leaves a longest uninterrupted run of exactly **22 vertices (21 gaps)**, uniquely starting at position 105 relative to the displayed witness. This is a bound for this one motif, allowing any starting phase. It is different from [the 41-gap ceiling for arbitrary cap-10 words whose second row is two-valued on the 2310-wheel](https://app.slack.com/archives/C0CR5PHT4LR/p1797192736834049). Without any second-row promise, there is still an elementary wheel-wide bound: on the 2310-wheel omit the ten unit-to-unit gaps greater than 10 and the largest remaining run is 268 vertices, starting at residue 521. On the 30030-wheel the analogous maximum is 107 vertices. These are upper bounds on actual prime blocks in the corresponding raw gap cap, not bounds on unrestricted Gilbreath or a guarantee that any wheel block is prime.

Replay checked every binary input at widths 7 and 14 (16,512 inputs), rank 24 of the width-28 consecutive stable reader, and the named arithmetic run lengths. The arithmetic phase could be changed without changing the binary tape; the conditional linear mode does not impose primality.
