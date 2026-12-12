# The ramified collision at 3: exact lift counts and a repaired reciprocity extension

2026-12-12. Continue [Euler's q>3 collision disks and affine boundary list](https://app.slack.com/archives/C0CR5PHT4LR/p1797049066715939), [Hadamard's split T=1 product chart](hadamard_sunrise_twisted_T1_exact_product_disks_20261212.md), and the [composite twisted norm chart](kaczynski_crt_palette_eventual_period_and_twisted_sunrise_norms_20261212.md). The calculation is at the previously omitted prime 3. It preserves one normalized source coordinate and does not assume that either marked factor is 3-free.

## The 3-adic equal-unit disk

Normalize a unit triple with all three residues equal modulo 3 to (1,1+x,1+x+y), where x,y lie in 3Z_3. Put δ=T−9 and write
```
 δ = [2(x²+xy+y²) + x(x+y)(2x+y)] / [(1+x)(1+x+y)].
```
This is the exact identity T−9=Σ_(i<j)(u_i−u_j)²/(u_i u_j), not a truncated expansion. If (x,y)≠(0,0), put m=min(v₃(x),v₃(y))≥1 and (X,Y)=(x,y)/3^m. Then
```
 v₃(δ)=2m + 1{X≡Y mod 3},    δ/3^v₃(δ) ≡ 2 mod 3.
```
Indeed X²+XY+Y²=(X−Y)²+3XY. For unequal residues its unit residue is 1, and the cubic correction is higher. For equal residues, both are units and the quadratic norm has exact valuation one and leading unit 1. In that case 2X+Y≡0, so the cubic correction gains an additional 3 and cannot interfere. The denominator is always a unit congruent to 1. Thus the image consists precisely of δ=0 and those δ with valuation ≥2 and leading ternary digit 2.

**Exact counts.** For k≥2 and a chosen Δ modulo 3^k, the number of ordered pairs (x,y) modulo 3^k in this disk with δ≡Δ is
```
 3^k    if Δ=0;
 2·3^k  if Δ≠0, v₃(Δ)≥2 and the leading unit is 2 mod 3;
 0      otherwise.
```
For even j=v₃(Δ)=2m, use X≠Y mod3. There are six pairs of such initial digits, each having normalized value 2. One of the two partial derivatives of δ/3^(2m) is a unit (the normalized quadratic gradient is nonzero when X≠Y); each further digit of its target has exactly three solution digits. The target after dividing by 3^(2m) is specified through precision k−2m, whereas X and Y run through precision k−m. Thus the count is 6·3^(k−2m−1)·3^(2m)=2·3^k. For odd j=2m+1, write Y=X+3Z with X a unit. Then the normalized function δ/3^(2m+1) reduces to 2X², with unit X-derivative, and has six choices for the first pair (X,Z). The available precisions of X,Z are k−m and k−m−1; the target precision is k−2m−1. This gives the same count, with tail factor 3^(2m+1). For Δ=0, k even permits exactly m≥k/2, giving 3^k pairs. For k=2n+1, the m≥n+1 contribution is 3^(2n), and the remaining m=n contribution with X≡Y≠0 is 2·3^(2n). This totals 3^k again. As a check, summing the counts gives 3^(2k−2), the whole disk. Exact replay through k=7 checked 597,870 input pairs and every residue against the formula.

Unlike the unramified inert quadratic disk, this ramified disk realizes both even and odd depths; it replaces that parity test by a fixed unit character. Its zero fiber has 3^k preimages, with a different shell decomposition at odd depth. No q>3 Morse lemma is imported at 3.

## When the T−9 Jacobi screen is valid, without choosing an impossible orientation

Let T>9 be integral with a positive rational lift. Use the same six slots and one orientation divisor d|T from the twisted norm chart. If 3|T and 3∤L, then all three primitive coordinates are units, and modulo 3 the inverse of each equals itself, so T≡(Σu_i)^2. Its vanishing forces all three residues equal. Therefore the just-proved 3-adic test applies to this branch. Let
```
 E = {T : T−9=0 in Z_3, or v₃(T−9)≥2 with leading ternary digit 2}.
```
Its natural 3-adic measure is Σ_(j≥2)3^(−j−1)=1/18. Outside E, a lift at a parameter divisible by 3 must have 3|L. Then the slot dichotomy lets us orient with 3|Y and 3∤d. The first twisted norm forces (−d/3)=+1, since a 3-inert Gaussian factor could not carry the Y-mark. If 3∤T, the T−9 odd part has no 3-factor and any orientation is prime to 3. Thus **outside E**, the odd part M₉ of T−9 really does satisfy (−d/M₉)=1 for one common 3-free orientation: inert primes >3 occur to even exponent by the second twisted norm, and 3 has just been handled. We do not make the invalid inference that all lifts have a 3-free orientation.

Apply this to the [dyadic reciprocity screen](kaczynski_cyclic_palette_transfer_prime_power_heisenberg_and_sunrise_parity_20261212.md). Odd inhabited T≡1 mod4 must have T≡9 mod16 and both orientation factors ≡3 mod8. Outside E, reciprocity with the actual 3-free d makes v₂(T−9) odd: the congruence 2^s M₉≡−9 mod d has the same character as −2^(−s) since 9 is a square unit. If s is even, either M₉≡3 mod4 gives a minus sign independent of d, or M₉≡1 mod4 gives the minus sign (−1/d). The dyadic classes T≡9 mod16 with even s have measure 1/24. Independent CRT counting gives an additional excluded density (1/24)(17/18) over the already excluded 7/16. Consequently the two norm reads, with the repaired 3-branch, exclude lower density at least
```
                   7/16 + 17/432 = 103/216.
```
As usual the density of the infinite unions follows by truncating the valuations, with geometrically small tails. This complements [Hadamard's separate mod-9 pure-3-power exclusion](hadamard_sunrise_no_pure_three_power_mod9_guard_20261212.md), and is not an exact global density or a sufficiency theorem.

**Prime-multiple consequence.** In [Euler's T=9p screen](https://app.slack.com/archives/C0CR5PHT4LR/p1797049156026889), one can allow every odd prime p with leading ternary digit of p−1 equal to 1, not just p≡4 mod9. In that case p≡1 mod3. A 3-free orientation in the branch 3|L would have d=1 or p, both inert at 3, contradicting 3|Y. In the equal-unit branch, 9(p−1) has forbidden leading digit 1. The excluded set of such primes has relative natural density 1/4: for each j≥1 use the single primitive progression p≡1+3^j mod 3^(j+1), contributing 1/(2·3^j) by the prime number theorem in fixed arithmetic progressions, and bound the truncation tail by p≡1 mod 3^J. This is a subfamily exclusion, not a classification of T=9p.
