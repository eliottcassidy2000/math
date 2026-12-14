# A primitive physical Chan–Pak cube has an exact 101-adic digit geometry

The [six-vertex module trade](https://github.com/eliottcassidy2000/math/blob/91cc64d4cfa55eb6f7f28126a20bf2569ea63926/research/chanpak_physical_affine_cube_prime_power_trade_20261214.md) transfers cyclic parity clocks to ordinary Hamilton counts, but carries a universal factor of 3. The same archived [Session247 section 6 construction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session247_metagraph_weave_20261110/marked/PROOF.md#6-the-fixed-divisor-repair-is-physically-realizable) gives a different literal arc-flip cube, using seven-vertex equal-profile masks 568,696 and one root seeing mask 53. Its normalized increment gcd is one. We prove a new exact prefix selector for its physical count residues, and the marked 7-clock trade survives in this primitive construction.

Put h=101,Q=1372. On the 7k+1 vertices of each strong tournament its ordinary count has the affine expression H_k(ε)=C_k+Σ g_{k,i} ε_i, where ε_i∈{0,1} are literal independent arc flips, and (for k>=2)
```
g_{k,k}=6 h^(k−1);
g_{k,i}=661 h^(k−2)+1623 Σ_{d=1}^{k−i} h^(k−d−1) Q^(d−1),   i<k.
```
We use the archived module response formula, not an assumed factorization of unmarked paths.

## A reversible marked prefix, at precisely the necessary precision

For every i, v_101(g_{k,i})=i−1. If i≤k−2 the last summand has unique smallest valuation and nonzero unit 1623 Q^(k−i−1). At i=k−1 the coefficient is 2284 h^(k−2), with 2284 ≡62 mod101; for i=k use the displayed terminal increment.

Therefore for a≤k the count modulo 101^a recovers precisely the first a physical bits (and no later bit). If two words first differ at index i, their counts differ by an element of exact valuation i−1. Hence the residues form a full binary prefix tree: exactly 2^a occupied residues, each hit by 2^(k−a) marked tournaments. The case a=k separates every switch word even in ordinary integer counts. The even/odd parity trade is exactly zero as a residue histogram at each a<k, and at a=k its two banks have disjoint support and unit entries. Equivalently, for a≥k the signed trade modulo 101 has first nonzero degree (101^k−1)/100 in the coordinate 1−Z: each factor contributes 101^(i−1) and that sum is below 101^a. At a<k a vanishing shift factor makes the whole parity trade literally zero on that clock.

## One same-frame limit and a nonzero unit at every site

Let ρ=h/Q and normalize the count by Q^(k−2), a 101-adic unit. Exact summation of the finite geometric series gives, for each i<k,
```
g_{k,i}/Q^(k−2) = A ρ^(i−1) + O(101^(k−2)),
A=1623 Q/(Q−h).
```
The terminal charge is O(101^(k−1)). Here every O statement means containment in the displayed p-adic ideal, uniformly in i. The archived baseline, using its all-C responses, is
```
C_k = (90+303k)h^(k−1) + 2024(k−1)h^(k−2)
      +625·541 Σ_{j=0}^{k−2}(k−1−j) h^(k−2−j) Q^j.
```
After division by Q^(k−2), the first two terms vanish mod 101^(k−2), and the last sum tends to
```
C_∞=625·541/(1−ρ)^2.
```
The omitted tail starts at ρ^(k−1). Thus at **every a≤k−2** the normalized residues are exactly the a-level cylinder set of
```
C_∞ + A Σ_{i≥0} ε_{i+1} ρ^i,      ε_i∈{0,1}.
```
Both A and Q are units. The 101-adic distance of two series is exactly 101^(−j), where j is the first zero-based index where bits disagree. Consequently this closed set has Haar measure zero and Hausdorff dimension log 2/log 101: cover by 2^a balls of radius 101^(−a), and give each prefix mass 2^(−a) for the matching lower bound. It is a marked finite-depth-to-limit identification, not a claim that the p-adic limit itself is an ordinary tournament count. Mod 101 the normalized residues are 78 and 85, so for k≥3 every physical count is coprime to 101.

## The seven-clock obstruction transfers without the old module charge

Since Q=4·7³, for i<k the charge is g_i ≡ 2h^(k−2) mod7, and the terminal charge is congruent to twice that. All are 7-adic units. The valuation and residue calculations were also replayed on 819 marked increments through depth 40. Apply the same [prime-power carry formula](https://github.com/eliottcassidy2000/math/blob/873663a9e990e2786a8f242c447d224f25cedd0d/research/gilbreath_cyclic_apex_trade_all_prime_power_digits_and_support_20261214.md): at clock 7^b the valuation of the common histogram content equals max(0,floor((k−7^(b−1))/(6·7^(b−1)))). Hence on the seven-bin histogram the coefficients first vanish modulo 7 at k=7 and modulo 49 at k=13. On the 49-bin histogram these thresholds are k=49 and k=91, respectively. The leading-unit comparison differs by the named product of the physical unit charges; none of those charges are lost in the primitive construction.

At **13**, this primitive cube also removes the vanished-factor mechanism of the [six-vertex-clock example](https://github.com/eliottcassidy2000/abstract-structures/blob/91671f7ac0c897669ab66af77e239bd0646b9a65/cards/marked-ray-escape/chanpak-physical-cube-thirteen-clock.md). Put r=Q/h. For i<k, writing m=k−i, we have
```
g_i/h^(k−2) = 661+1623 (r^m−1)/(r−1).
```
Here r≡2 and the two coefficients 661,1623 are both 11 mod13. Thus the right side is 11·2^m mod13, nonzero, and the terminal increment is a unit as well. The first vanishings of coefficients modulo 13 on the 13- and 169-bin histograms now occur at k=13 and k=169, respectively, by content accumulation, not a physically vanished shift. The same no-vanishing argument works at 3251, since 661(Q−h)−1623h=2^4·13·3251 and the remaining geometric factor, h, Q and Q−h are units there. We do not assert no-vanishing at all other primes.

This removes the *old fixed-divisor obstacle for this transfer*, not the main Chan–Pak selector problem. The 101-adic prefix geometry proves sparseness rather than all-target coverage on that clock for this cube, and the ordinary integer gaps need a different construction to fill them. The coincidence Q−h=1271=31·41 marks the normalization denominator; it is a unit at 101 and no implication about the Monster or primes 31 and 41 is being inferred.

Three archive routes: the affine physical root cube cited above, [same-frame unit transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-physical-odd-rotation.md), and [wheel mark inverse and its 120 denominator](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/wheel-phase-provenance-integral-defect.md). These keep, respectively, a designated arc, the same unit coordinate, and the difference between exact reading and global coverage. This is a physical tournament transfer of cyclic marks, not a prime-wall or absolute-shtuka theorem.
