# Cyclic 63/223 — 000028: dyadic and ternary exceptional cubic shells
Source: [pinned opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000028-ekem-from-code-equivalence/README.md), high-level fixed-coordinate context only. Independent p-adic arithmetic closing the small-prime depressed-cubic cases left open in [the preceding value-shell theorem](https://github.com/eliottcassidy2000/math/commit/8e4b3d043136f8c771dfe9ad41235f0e6a28581f). No code-recovery or cryptographic method.

Consider f(x)=x³+p^v u x with p=2 or3 and u a p-adic unit; v>=0 or infinity (pure cube). At p3 this covers depressed cubics specifically, not all ordinary cubics (depressing may require division by3).

## Complete dyadic image count
At p=2 each shell x=2^t z, z odd, 2t<v, 3t<k gives 2^(k-3t-1) residues: normalized leading cubic has odd derivative, fills all odd units by Hensel. For finite v=2a, the remaining domain gives exactly multiples of 2^(3a+1), since z³+u z has image all even numbers (even input has odd derivative). For v=2a+1 the remaining domain gives all multiples of 2^(3a+2), by the unit linear term. At level k add 2^max(0,k-e) for tail exponent e. For v=infinity add only one zero residue. Thus all dyadic depressed cubics follow a valuation-only formula independent of unit.

## Complete ternary image count
Let G(K,w,u) denote number of unit outputs of z³+3^w u z for w>=1 (w=infinity allowed), precision K>=1. Then
    if w=1 and u≡−1 mod3: G=2 for K<=3; G=4*3^(K-4) for K>=4;
    otherwise: G=2 for K=1; G=2*3^(K-2) for K>=2.
Proof regular case: each unit residue class mod3 has derivative valuation exactly1 and fixed output mod9; changing input by 3^r b, r>=1, changes output at digit r+1 by a unit multiple of b. Two classes distinct mod3. Exceptional case w1,u≡−1: choose α with α²=−u, so unit inputs are α+3z and −α+3z. Expand exactly
    f(α+3z)=−2α³+27 z²(α+z),
and analogously at −α. Mod3 the inner polynomial has two values, each with a simple companion root (0 at z=−α and 2α³ at z=α); every lift occurs. Each unit chart therefore occupies two classes mod81 over one class mod27. This is the additional ternary critical split, not naive cubic valuation.

For general finite v add G(k−3t,v−2t,u) for all 2t<v and 3t<k. If v=2a, remaining domain p^a Z_p gives tail exponent e=3a+[u≡−1 mod3]: reduction of z³+u z is (1+u)z and all roots are simple, so fills either all residue classes or only zero, fully lifted. If v=2a+1 remaining domain gives tail exponent e=3a+2 by a unit linear term. Add 3^max(0,k−e); for pure cube, sum shells w=infinity plus one zero. All shells and the final tail have disjoint valuations. This is the whole exact image-size law for the stated depressed family.

## Replay
1,000 combinations of p=2 (k<=15), p=3 (k<=10), v=0..8 or infinity and four named unit coefficients, with exact value-set enumeration, 6,164,240 evaluations. All agree. At p3,k8, v1: u=1 gives 2187 values, u=5 gives 1053; at v2 the respective counts1701,1539. Thus the odd-prime ternary critical chart genuinely needs the unit sign in addition to valuation, unlike p2. This is a local image-support counterpart to Fermat's new triple-root collision moments and Neményi's square-branch moment law.

## Three roots
- [Gilbreath cubic-wheel all-prime-powers archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cubic-wheel-all-prime-powers.md): primitive z²(z+1) simple-root companion behavior supplies the inner exceptional ternary chart.
- [Marked dyadic critical sheets](https://github.com/eliottcassidy2000/math/blob/d14ac982237fe3d32443f63a16c91eff55ab32b3/research/gilbreath_cubic_dyadic_critical_sheets_exact_20261214.md): exact normalized small-prime unit classes cannot be replaced by prime-field squares.
- [Cubic near-triple-root carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-wheel-near-triple-root-carry.md): two competing valuations generate a third tied chart; now the dyadic and ternary supports are exact.
No prime-gap bound or Gilbreath conjecture resolution is asserted.
