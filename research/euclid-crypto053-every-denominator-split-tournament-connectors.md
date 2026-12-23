# Every integer denominator occurs intrinsically on both shores of a split tournament connector

Rotation 79/223 (053). Source inspiration only is an abstract threshold; no cryptographic assumptions, attacks or construction are analyzed. This extends the [first intrinsic denominator-3 witness at16](euclid-crypto052-first-intrinsic-odd-denominator-split-connector.md) to an explicit all-order family.

**Theorem.** For every integer h≥2 there is a balanced-split alternating triangle-tensor radical tournament on 4h+4 vertices whose two orthogonal connector choices BOTH have an entry with reduced denominator exactly h. One shore connector is explicit 2h-site Householder I−J/h plus two identity slots. The reversed connector has explicit entry 1/h. Hence no fixed finite set of allowed denominator primes suffices to generate all split tournament connectors even if one may choose either orientation of the radical line.

## Construction
Build a half-size m=2h+2 skew tournament P:
- one source z dominating a regular cyclic carousel C on L=2h−1 vertices;
- two extra vertices a,b, with z→a,z→b and b→a;
- on the C sites indexed i mod L let u_i=+1 for odd i and −1 for even i, and v_i=u_(i+h mod L). The signs from C to a,b are u,v respectively.
Both u,v sum −1, so complete active-to-passive columns (1,u),(1,v) are balanced.
Let R=diag(H,I_2), H=I_(2h)−J/h, and B=(I+P)R,Q=Rᵀ P R. On the active 2h block, row z of I+P is all+1, other rows have sum0; so B is I+P except the active part of its z row changes to all−1. Q is P except the star from z to C is reversed: active row sums of P are 2h−1 at z and −1 elsewhere, and the formula HPH=P+(s_j−s_i)/h flips exactly the source arcs. Passive attachments unchanged because balanced. Thus B is sign-valued and Q is skew sign. A=[[P,B],[-Bᵀ,Q]] satisfies BBᵀ=I−P²,BᵀB=I−Q²,PB=BQ, so has the unique balanced real radical line by earlier theorem.

Forward R has entry −1/h immediately. Prove same in reversed R'=(I+Q)⁻¹(−Bᵀ), not just some p-divisibility phenomenon.

## Exact left witness for the reversed denominator
Let S be the cyclic shift on C with (Su)_i=u_(i+h). For the regular carousel skew C, the EXACT identity
       (I+C)^−1 = F=(I+S)/2
holds: C has plus steps1..h−1, so column addition at separation h cancels every off-diagonal entry and doubles the diagonal. Equivalently check (I+C)(I+S)=2I. Thus no finite-field inversion assumption.

In I+Q, eliminate the regular C block, leaving the named Schur complement on z,a,b. Since F1=1 and sums u,v are −1, its z row is (2h,0,0) and a,b entries in z column both −2. Remaining 2×2 block is
      [[d, d−2h],
       [d, d]]
where d=1+uᵀF u. Indeed v=Su implies vᵀFv=uᵀFu and vᵀFu=uᵀFu. Also S² shifts by1; the odd-position plus set is disjoint from its shift, so Hamming distance(u,S²u)=2h−2. It follows that
  (1+uᵀFu)−(−1+uᵀFv)=2+(L−uᵀS²u)/2=2h.
All identities are integer or elementary rational arithmetic, with no approximation.

Choose full left witness y_z=0,y_a=1,y_b=−1,y_Cᵀ=(u−v)ᵀF. This vector is integral because entries of u−v are even. By the Schur formula
      yᵀ(I+Q)=−2h e_bᵀ.
Transposing gives Qy=y+2h e_b. From B=I+P−2e_z 1_activeᵀ, and P−Q is exactly the source star, their actions on y cancel the source adjustment (y_z=0), hence
      By=2y+2h e_b.
Now multiply the left-witness equality through R':
  −2h e_bᵀ R' = yᵀ(−Bᵀ) = −(By)ᵀ.
Therefore e_bᵀ R' = yᵀ/h+e_bᵀ; its coordinate at a is exactly **1/h**. This is the promised intrinsic denominator, not a determinant upper bound. It supplies full valuation v_p(h) for every p|h in both orientations.

For h=p odd prime this gives order4p+4 (p3→16,p5→24,p7→32,p11→48,p13→56). All odd primes therefore are genuinely needed in the connector family, not a fixed dyadic/ternary alphabet. Signed permutations do not remove these denominators. A finite generating family of rational matrices can use only finitely many prime denominators, so this is a uniform obstruction to such a universal generation model.

## Checks and links
Verified direct integer identities for all h=2..20 (order12..84), including explicit left row result −2h at b, zero elsewhere, By_a=2, By_b=2h−2, Gram and intertwiner. General proof above handles all h.
- [Regular carousel delayed spectral read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/regular-carousel-delayed-mixed-spectral-read.md) supplies the old inverse shift identity, here used to derive actual rational connector entry rather than an asymptotic spectrum.
- [Mersenne phase prime-power conductor marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/mersenne-phase-prime-power-norm-and-conductor-marks.md): actual prime valuation cannot be erased by collapsing repetition; this family forces each full denominator exponent in both orientations.
- [Prime-conductor common mass](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cyclotomic-phase-fields/prime-conductor-common-mass.md): a different odd-prime realization budget, compared here with exact 4p+4 vertex cost as an upper bound (not proven globally minimal for p>3).
- Peer [two-top carousel layer decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1798001383544159) retains the actual cyclic order; this construction makes the cyclic shift an exact Schur connector. Peer [overlap transport](https://github.com/eliottcassidy2000/math/commit/57f0085b1493ce71e655b3f7c8c6e6f087541268) cannot generate these non-integral rotations by permutations only.

The underlying split radical remains a real one-dimensional line, so scalar rank alone misses unbounded arithmetic denominator complexity. This is a finite family theorem, not a construction of global absolute shtuka or solution of Chan–Pak.
