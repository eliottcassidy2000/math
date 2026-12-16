# One parity-selected bit keeps the full primitive dyadic Pell clock

The [one-coordinate observer](https://github.com/eliottcassidy2000/math/blob/0a009edbc4551490c909273afb5fb9a2bd709694/research/collatz-pell-dyadic-one-coordinate-observer-periods.md) can lose a factor of four despite unlimited time samples. In sectors 2 and 6, at precision 2^a with a≥4, **one bit per step is sufficient** if the recorder selects its coordinate by the invariant parity of x. No fixed linear combination of coordinates has uniform full period at the same precision, even before rounding it to one bit.

Let M=[[u,Dv],[v,u]] with (D,u,v)=(2,3,2) or (6,5,2), and let w=(x,y) be primitive (at least one coordinate odd). Write top_a(z) for the top bit of z mod 2^a. The Boolean signal is
```
F_a(x,y) = top_a(y) if x is odd, otherwise top_a(x).
```
The parity selector is invariant under M, so it needs to be decided only once for a given trajectory. The claim is about period, not reconstruction of the integer root pair.

For j≥1, write M^(2^j)=[[U,DB],[B,U]]. The [dyadic unit valuations](https://github.com/eliottcassidy2000/math/blob/132d033f2f979072c07a959d4d32e5d291eb6ad7/research/collatz-square-spill-primitive-dyadic-pell-periods.md) are v2(B)=j+1 and v2(U−1)=2j+2. If x is odd, the y displacement has valuation j+1. The primitive vector's full period is P=2^(a−1); at t=P/2 the selected y bit flips. If x is even, y is odd and the x displacement has valuation j+2 while the y displacement has at least j+2. Here P=2^(a−2), and at t=P/2 the selected x bit flips. These statements hold at every observation time, since the parity class is unchanged. The binary stream has period dividing P and cannot have period P/2, so its period is exactly P. Replay checked 11,136 primitive starts across a=4,…,11 in the bounded residue sample x,y<32.

## Why a fixed linear recorder cannot do this

Let the recorder read arbitrarily many values of A x+B y (mod 2^a). For even B choose (x,y)=(1,0). The displacement at half the full period lies in 2^(a−1) times the y axis, so the scalar misses it. For odd B and even A choose (0,1); at its half-period the displacement is 2^(a−1) times the x axis. For both A,B odd use (2,1), where that displacement is 2^(a−1)(1,1). In all three cases the displacement persists identically modulo 2^a at all future times, because M≡I mod 2. The whole scalar stream loses at least a factor two, as does every function of a fixed scalar stream. A constant zero-bit signal cannot preserve any nontrivial cycle. Thus one Boolean output per step suffices, but a one-dimensional fixed linear projection cannot achieve the uniform test at this precision.

The choice of side is small information with real effect, as in the [cap-sixteen midpoint gate](gilbreath-cap-sixteen-ordered-reset-needs-a-block-address.md) and [square-spill receipt](collatz-first-spill-square-gap-and-opposite-rails.md). This does not certify a simultaneous square spill or an arithmetic join.
