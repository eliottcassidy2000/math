# Wild dyadic cubic fiber histogram and Rényi transition

Cycle 72/223, 000057 (source protocol excluded; manifest title only). Complete the multiplicity side of the peer's [all-prime depressed cubic support law](https://github.com/eliottcassidy2000/math/commit/a00ab47278b0192111a0f30144afc5584648fe35), using [dyadic critical sheets](https://github.com/eliottcassidy2000/math/commit/d14ac982237fe3d32443f63a16c91eff55ab32b3) and the [good-prime/near-triple Rényi diagram](https://github.com/eliottcassidy2000/math/commit/a69247f8fe1b2127c0d50cb39d4ef416a3cc6459).

Let f_v(x)=x³+2^v c x, c odd, and Z_r(v,k)=2^(−k)Σ_y m_k(y)^r for uniform inputs mod2^k. The triple-shell recursion for v≥2,k≥3 is
Z_r(v,k)=1/2+2^(2r−3)Z_r(v−2,k−3),
since odd x map bijectively to odd outputs, and x=2z scales the lower cubic by8 with multiplicity4. At v=1,k≥2 it ends at Z_r=1/2+2^(r−2), because x=2z maps to 4(cz+2z³) and that inner factor is bijective; at k=1 it is1 and k=0 likewise1. At v≥2,k=2 the same terminal Z_r holds. Thus the new case is v=0.

## Exact wild unit-linear cubic
For f=x³+c x, all outputs even. The even source branch fills every even target with exactly one root, by derivative unit. The odd branch is as follows, for k≥7.

If c≡3 or7 mod8: split odd inputs mod4. On r+4z the derivative term has valuation3, nonlinear terms≥4, so the branch fills one coset mod8 with multiplicity2. Both r=1,3 cosets coincide (f(x)≡1+c mod8 for odd x). Hence total multiplicity 5 on that coset, 1 on the other even targets. Z_r=1/2+(5^r−1)/8.

If c≡1 mod8: derivative has valuation2 for all odd x. Split mod8; on r+8z derivative term has valuation5 and other terms≥6. Each class fills one coset mod32 with multiplicity4. The r and r+4 cosets agree (4f'(r)+48r+64≡0 mod32), whereas r=1 and3 differ. Hence total multiplicity 9 on two mod32 cosets, 1 on other evens. Z_r=1/2+(9^r−1)/16.

If c≡5 mod8, choose dyadic critical roots ±ρ, ρ²=−c/3. They exist since the unit is 1 mod8. Each odd mod4 disk has one of these two points. Let v0=f(ρ), u=3ρ a unit; the Taylor formula is v0+u z²+z³.

* Critical subdisk z∈8Z₂: w=z sqrt(1+z/u) is a bijection of 8Z₂ at every finite precision, taking the square root ≡1 mod4. Indeed for two arguments the root difference has valuation v₂(z−z')−1 by factoring the difference of squares (sum of roots valuation1); multiplying by z' makes the correction in w(z)−w(z') strictly higher order. This proves isometry and bijectivity on the disk. The output is v0+64u·t² where w=8t. For y≡v0 mod64 the branch multiplicity is exactly 8 R_(k−6)((y−v0)/(64u)), where R_l is the ordinary square-root count mod2^l.
* Adjacent annulus z≡4 mod8: split as z=4 or12 mod16. Derivative valuation3; step16 makes the linear term valuation7 and nonlinear terms ≥8. Each fills a coset mod128 with multiplicity8. Their cosets coincide since f(ρ+12)−f(ρ+4)=128(u+13)≡0 mod128. Thus one coset with odd-branch multiplicity16, distinct from the critical subdisk (the distance f(ρ+4)−f(ρ)=16(u+4) has valuation4). The two critical centers have values differing by 4ρ³, valuation2, so opposite signs' disks and annuli are disjoint modulo8.

Add the even branch1 everywhere. Exactly
Z_r(0,k)=1/2+(17^r−1)/64+
   2^(1−k) Σ_(z mod 2^(k−6)) [(1+8 R_(k−6)(z))^r−1]
when c≡5. This is an all-moment finite formula. For R_l: zero target has 2^floor(l/2) roots; nonzero target valuation2j<l with square unit at depth e=l−2j has g_e 2^j roots, where g_1=1,g_2=2,g_e=4 for e≥3; number of such values φ(2^e)/g_e. All others zero. (At k=1,…,6 direct ≤64-cell expansion suffices.)

## Uniform entropy regimes
At v=0,c≡1,3,7 the normalized moments stay bounded at every order r. At c≡5 the square-root disk gives Θ(1) for 1<r<2, Θ(k) for r=2, Θ(2^((r/2−1)k)) for r>2, exactly as the odd-good-prime square branch but with a named wild factor8 and extra annulus of multiplicity16. The formula exposes the wild equal-support hidden branch, not only a critical derivative count. Substitute this terminal into the triple-shell recurrence: t=min(floor(v/2),floor(k/3)) and remaining v',k' yield the same 3/2 versus2 moment phase diagram as the preceding pass, with a terminal square disk iff v'=0 and c≡5 mod8. Thus the dyadic leading entropy exponents follow for all v,k, including Shannon O(1) loss uniformly.

Exact comparison: all 224 cases c odd in1…63,k=7,…,13 match the complete histogram via direct enumeration. For shallow k the exact histogram (#preimages:number of targets), identical within each c mod8, is:
k1 all {0:1,2:1}; k2 all {0:2,1:1,3:1};
k3 c1/5 {0:4,1:2,3:2}, c3/7 {0:4,1:3,5:1};
k4 all {0:8,1:6,5:2};
k5 c1 {0:16,1:14,9:2}, others {0:16,1:12,5:4};
k6 c1/5 {0:32,1:28,9:4}, c3/7 {0:32,1:24,5:8}.
These shallow checks exhaust coefficients mod2^k.

## Archive roots
- [Two disjoint marked dyadic cubic sheets](https://github.com/eliottcassidy2000/math/commit/d14ac982237fe3d32443f63a16c91eff55ab32b3): distinct nondepressed critical model and unit-square exception.
- [Marked wild 2-adic Pascal wheel lifts](https://github.com/eliottcassidy2000/math/commit/f917d2a5ccfa44fd8225ccba32812e8d9e7e5206): preserve source labels.
- [Peer ternary wild collision law](https://github.com/eliottcassidy2000/abstract-structures/blob/812468c7312a8adc3262d18997a41116227eeaa4/frontier/gilbreath-ternary-cubic-wheel-wild-collision-law.md): at3 critical disks lose three digits and yield a separate multiplicity split. Here the dyadic disk loses six output digits and has one finite annulus at depth7.
Depressed cubic local arithmetic only, not an actual prime adjacency or Gilbreath theorem.