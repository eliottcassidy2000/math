# Doubling, folding, and forgetting on the width-23 primitive-triple strip

This extends the [2047 to 88573 transfer](../decimal_2047_dual_repunit_20261208/README.md),
the [mod-9 marked carry](../mod9_vortex_solfeggio_marked_carry_20261208/README.md),
and the [Berggren sum–difference chart](../chanpak_berggren_divisor_twins_20261123/README.md).
The exact novelty is a synchronized first 23-adic digit and a lift
between two actual primitive triangles.

## 1. The two base clocks agree a digit deeper at 23

The two factorizations are
\[
2^{11}-1=23\cdot89,\qquad (3^{11}-1)/2=23\cdot3851 .
\]
The [previous decimal note](../decimal_2047_dual_repunit_20261208/README.md)
computed that both 2 and 3 have order 11 at 23. But there is a stronger
identity:
\[
3^{11}-2^{11}=23^2\cdot331,\qquad
3^{11}\equiv2^{11}\equiv461\pmod{529}.
\]
Neither return is identity modulo 529; their nonzero first digits
agree. Thus **the relative unit \(3/2\) retains order 11 modulo 529**,
while either 2 or 3 alone has order 253 there. This is the relative
base-3/2 Wieferich condition, not the ordinary base-2 one.
By odd-prime lifting of the exponent, for every positive integer m,
\[
v_{23}(2^{11m}-1)=v_{23}(3^{11m}-1)=1+v_{23}(m),\qquad
v_{23}(3^{11m}-2^{11m})=2+v_{23}(m).
\]
For the last equality apply the same binomial lifting to the unit
\((3/2)^{11}\). Thus dividing both repunit counts by the common
\(23^{1+v_{23}(m)}\), the normalized binary cofactor is exactly
**twice** the normalized ternary cofactor modulo 23, but not
modulo 529. At m=1 these are 89 and 3851, so \(89\equiv2\cdot3851\bmod23\).
This is not generic for the two consecutive shared clocks:
modulo \(47^2\), \(2^{23}\) and \(3^{23}\) have residues 1035 and
1364, differing by \(7\cdot47\), so their returns already disagree
in the first lifted digit.

This also distinguishes the
[earlier rational three-cycle multiplier at 23](../prime23_cycle_stripes_euler_cost_20261203/README.md).
The unit \(35/8\) has residue order 11, but
\(35^{11}-8^{11}\equiv-23\bmod529\), so its first lifted
return is nonzero. Equal periods at 23 do not identify the
lifted dynamical systems.

## 2. One primitive strip, three different operations

For coprime odd integers \(0<a<b\), use Euclid spinors
\(m=(b+a)/2,\ n=(b-a)/2\). They are coprime and of opposite parity.
The resulting primitive triple, ordered by odd leg, even leg,
hypotenuse, is
\[
T(a,b)=(ab,\ (b^2-a^2)/2,\ (b^2+a^2)/2).
\]
On the strip \(a=23\) the repunit counts are the **odd legs**:

| b | Euclid spinors | Triple |
|---:|---|---|
| 89 | 56,33 | 2047,3696,4225 |
| 3851 | 1937,1914 | 88573,7414836,7415365 |

Both have hypotenuse-minus-even-leg \(23^2=529\).
In the [Berggren coordinates](../chanpak_berggren_divisor_twins_20261123/README.md),
the fixed-a branch increases b by \(2a=46\); it preserves the
residue of b on this strip. The three maps have precise meanings:

1. **Doubling moves.** On the strip's 22 odd residue rails modulo
   46, identify each phase with its residue modulo 23. The affine
   lift \(b\mapsto 2b+23\) stays odd and coprime to 23, and
   doubles the phase. It is not itself the native fixed-a
   Berggren child. For our two actual triangles the lift of
   3851 is 7725, and **166 backwards fixed-a moves of size 46**
   reach 89. All intermediate b's on this backwards segment
   stay above 23, so this is an exact positive primitive walk.
2. **The quadratic read folds.** If \(L\) is the even leg and
   \(C\) the hypotenuse, then \(2L\equiv2C\equiv b^2\bmod23\).
   This identifies the opposite residue rails \(b,-b\), but
   is not identifying two equal positive triangles. Since
   doubling has odd order 11 and \(-1\) is not in that subgroup,
   the two doubling orbits on the 22 phases are exchanged by
   negation. Squaring joins them **pointwise**, leaving one
   11-step clock with update \(y\mapsto4y\). In our two cases
   \(b^2\equiv8,9\) respectively, and \(4\cdot8\equiv9\bmod23\).
3. **The gap forgets the rotation.** The scalar \(C-L=a^2=529\)
   retains the strip but not *any* of the phase information.
   This is analogous to a digital root retaining a coarse
   address while losing the position within its rotation;
   it is not a decimal digit-root identity for the legs.

This distinguishes the two quotients. Modulo 9, the earlier
quadratic fold used the additive coordinate \(a\in\mathbb F_3\)
and folded two addresses *within* its three-position clock.
Here squaring a multiplicative residue folds two *different*
doubling cycles without shortening the surviving 11-cycle.

## 3. What the older 89 and 3851 marks do here

The Fibonacci prime 89 is the hypotenuse of \((39,80,89)\)
from \(8,5\). The Gaussian slope \(5/8\bmod89\) is exactly 34,
and the Fibonacci determinant identity gives
\(34^2+1=13\cdot89\). The ternary clock selects the **same**
square root of \(-1\): \(3^{11}\equiv37\) and \(3^{22}\equiv34\bmod89\).
Since \(3^{11}=46\cdot3851+1\), it follows that
\[
3851\equiv24\pmod{89},\qquad
3^{11}\equiv 46\cdot24+1=1105\pmod{89}.
\]
This brings back the [decimal carry 24](../decimal_2047_dual_repunit_20261208/README.md)
and the [1105 Carmichael/Gaussian packet](https://github.com/eliottcassidy2000/math/commit/65c2cf51e58a73b792dadb664c84d116591327ca)
as exact residues, but not as an equivalence of primality tests.
Contrast the two inert labels \(23,3851\equiv3\bmod4\):
they can enter the strip as odd-leg factors, but never individually
as hypotenuses of primitive Pythagorean triples. The arithmetic
role of a prime depends on the readout.

The Zeckendorf address of 3851 is \(2584+987+233+34+13\).
This is a reversible integer code, unlike either the quadratic
phase fold or the strip-gap projection. The two triangles have
odd legs with the physically available 23-path component from
the preceding repunit construction, but the tournament join
does not implement the Berggren moves or preserve the triangle
as a geometric object.

Replay: node replay.cjs. It verifies the congruences, finite orbit
quotients and explicit triangles; the valuation identities and
positive walk are proved above.
