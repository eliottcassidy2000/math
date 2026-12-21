# The fourth rotation carry has an exact abelian/nonabelian boundary

Continue the [fourth ordinary rung calculation](gauss-perfect-rotation-complete-complement-and-third-carry.md). Set s=e−1, assume e≥3, T≥e, and let b=min(s,T−s). The ordinary fourth rung is J × AGL₂(Z/p^s) × K where K=W⋊E, W=(C_(p^b))². Both named companions are centerless. In unit exponent coordinates E consists of units congruent to 1 modulo (p−1)p^(s−1), modulo the order (p−1)p^(T−1) of the old scalar group. Consequently E is cyclic of order p^(T−s). Its generator can be chosen to act by 1+p^(s−1) on the long order-p^(T−s) old center: use CRT to take that value on the p-shore and 1 on the tame shore. On W the action is the same scalar modulo p^b.

**Short side: T<2s.** Then b≤s−1 and the action is trivial. The whole carry K is C_(p^(T−s))³ and splits as a direct abelian factor of the fourth ordinary rung.

**Tall side: T≥2s.** Then b=s, and the action has order exactly p. The center and derived subgroup are
```
Z(K)=pW × E^p ≅ C_(p^(s−1))² × C_(p^(T−s−1)),
K′=p^(s−1)W ≅ C_p²,
K_ab=(W / p^(s−1)W) × E.
```
Indeed an element commutes with W iff its E exponent is divisible by p; its W component commutes with the generator of E iff it is divisible by p. The derived group is exactly the scalar commutator subgroup because each shore is abelian. The paired center-to-abelianization map on each short direction is 1↦p in C_(p^(s−1)) (zero if s=2); on the tall E direction it is 1↦p in C_(p^(T−s)). The center does not split off from the full fourth rung: its two W top digits lie in the nontrivial derived subgroup, whereas any central direct factor injects into abelianization.

Thus a *single* depth threshold T=2e−2 changes an actual split abelian carry into a class-two extension with two central commutator digits. It is the group-valued version of the tetrahedral mixed read: the fourth slot is zero on the entire short family but reads precisely the two named top digits in the tall family. This is a one-rung phase distinction, not a repeated Automorphism-tower update or a halting compiler. The endpoint e=2 is excluded because E can have a tame part and needs a separate test.
