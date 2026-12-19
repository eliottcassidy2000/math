# Ramified local projective descent: a fixed jet need not descend

Extend [Euler's arbitrary-contact criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/35f4df7f71cea086b01d5f5bdae99e5fa1ba9dfb/research/euler-arbitrary-contact-projective-descent.md), which treats an unramified extension. Write F⊂K for any finite extension of nonarchimedean local fields, O_F⊂O_K for their integers, e for ramification index, and normalize v_K on K. An ordered board has at least three distinct sections of P¹(O_K).

## Exact criterion

Pick any two anchors of contact depth d. If d is not a multiple of e, descent is impossible. Otherwise choose delta=pi_F^(d/e) and normalize the anchors to 0 and delta over O_K. For every remaining point define w_i=z_i/(delta-z_i) (infinity is w=-1). The board descends under PGL_2(O_K) to a board over O_F iff all three tests hold:

1. All named ratios w_i/w_3 belong to F.
2. v_K(w_3) is in eZ.
3. For d>0, the unit U=w_3/pi_F^(v_K(w_3)/e) modulo delta comes from O_F^×. For d=0 there is no unit constraint.

The first and second tests express the generic relative coordinates and the valuation class separately. The third compares a residue *image*, not simply a fixed subring.

**Proof.** Contact depth of a base pair is in eZ, and integral changes preserve it. When the depth is admissible, the anchors can be normalized over O_K to the stated pair; if the board descends the same normalization can be made on the base side over O_F. In the w coordinate the anchor stabilizer is multiplication by units u with u congruent to 1 mod delta when d>0, and arbitrary O_K^× when d=0: its z-matrix has diagonal (u,1) and lower left entry (u-1)/delta, and the lower right entry of any integral primitive invertible representative fixing 0 must be a unit. This preserves v_K(w_3), the ratios, and (for d>0) the unit residue. Conversely, choose a base unit b representing the prescribed residue and multiply by b/U. This is an allowed multiplier, and puts w_3 and all its named multiples into F. Each resulting F-rational projective point admits primitive O_F coordinates.

## Tame versus wild

Suppose K/F is Galois and the two valuation tests pass. A Galois-invariant labeled integral orbit is equivalent to the rational ratios and, when d>0, invariance of U modulo delta. This follows from the same stabilizer since the chosen anchors and delta are fixed. In the tamely ramified case this suffices for descent: inertia has invertible order, so averaging gives (O_K/delta)^I = O_(K^I)/delta. The residual unramified Galois group fixes exactly the base ring modulo delta (e.g., by unique residue Teichmüller expansions). The unit therefore comes from O_F.

In the wild case invariance alone can fail at any anchor depth d=2m, m>=1. Take K=Q_2(pi), pi²=2, F=Q_2, delta=2^m. In w coordinates put w_3=2(1+pi^(2m-1)) and w_4=3w_3. In z coordinates the two other points are delta w_i/(1+w_i); both lie strictly deeper than the anchor distance from 0, so the anchor depth really is minimal. The cross-ratio w_4/w_3=3 is rational, and v_K(w_3)=2. The unit U=1+pi^(2m-1) is fixed modulo pi^(2m): its conjugate differs by -2pi^(2m-1), of depth 2m+1. The conjugate board is thus integrally equivalent. But a base representative b would have v_K(b-1)=2m-1 by the ultrametric inequality, impossible since all nonzero base valuations are even. This gives a whole family of invariant marked orbits without base integral representatives; the obstruction is visible in the last marked digit. This is local projective orbit descent only, not absolute or global Frobenius gluing.
