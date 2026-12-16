# Four odd pages, the aliquot 13/20 clock, and two actions of order 36

This continues the [Beal equation ledger](https://github.com/eliottcassidy2000/math/blob/02ad350f2a10ceea6d5481dcc6dbc3d9fe31d29c/research/ramanujan-beal-equation-ledger-level-two-and-noncm-marked-fibre.md), the [fourth Riemann-sphere mark in the (2,3,r) archive](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/triangle_235_236_237_fourth_projective_mark_20261208.md), the [older signed odd-table carries](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/odd_tables_signed_carries_20261111/tournament/PROOF.md), and the [aliquot overlap audit](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/aliquot_divisor_overlap_20261028/THEORY.md). The dictionary below keeps track of what is forced, what was tuned, and what only shares a numeral.

## 1. The four offsets have an exact level-two read

For ordered marks (a,b;c,d)=(p−2,p+2;p,p+4) use cross-ratio (a−c)(b−d)/[(a−d)(b−c)]. It is −1/3. Taking the anharmonic variant 1−1/λ gives λ=4. Normalizing by x↦(x−p+2)/2 converts the four addresses to 0,2;1,3. These are the same marks for every p, not the same multiplication tables. If all four points approach infinity in the unnormalized sphere, their cross-ratio does not become a function of that collapsed quadruple: replacing p+4 by p+6 yields −1/2 with the same collapsed limit. A resolved marked frame supplies a directional value, not a new value for undefined arithmetic such as ∞−∞ or ∞/∞.

The [Legendre j formula](https://www.dma.ens.fr/~benoist/refs/Silverman.pdf#page=67) now gives
```
j(4) = 2^4·13³/3² = 35152/9,
j(4) − 1728 = 2^4·5²·7²/3².
```
For every residue prime ℓ>3 the four marks are distinct. Their unmarked projective stabilizer has four elements generically, eight at ℓ=5,7 (the harmonic cross-ratio orbit), and twelve at ℓ=13 (the equianharmonic orbit). Indeed each permutation changes λ through its six anharmonic values, with kernel the Klein four; the only coincidences at good primes are the roots of (λ+1)(λ−2)(2λ−1) or λ²−λ+1. At 5 and 7, j=1728 and the exact contact order is two; at 13, j=0 and the exact contact order is three. These special values are properties of the *residue projective configuration*, not primality tests on the four integer addresses.

The 13 is a genuine bridge to the divisor ledger:
```
13 = σ(9) = s(27) = Φ₃(3) = Φ₆(4) = Φ₃(−4).
```
The two arguments 3 and −4 are exchanged by the symmetry z↦−1−z of z²+z+1. It is this polynomial, not a fitted coincidence, that appears in the equianharmonic condition and in the prime-power aliquot sum.

## 2. Keep the integer pages: exact CRT and signed carry

For odd p≥5 take four moduli p−2,p+2,p,p+4. Any common divisor of two divides the difference. All pairs are coprime except possibly the endpoints p−2,p+4: their gcd is exactly 3 when p≡2 mod 3, and 1 otherwise. Thus the four marked residue tables admit every simultaneous product residue when p≢2 mod 3; when p≡2 mod 3, the only restriction is equality of the two endpoint residues modulo 3. The joint modulus is their product divided by that gcd. Necessity is immediate; sufficiency follows by the CRT, and every allowed tuple is attainable even as the residue of one actual integer product (choose one factor equal to 1). This is a sharp one-coordinate seam, not a projective cross-ratio computation.

For a single fixed odd page write ab=m q_m+r_m with 0≤r_m<m. Replacing the pair of factors by its product residue forgets q_m; even the four-page read forgets translation by the joint modulus L, which changes q_m by L/m on page m. This is the integer carry that the Riemann-sphere normalization cannot supply. Also, two pages spaced by four have the same sign s∈{±1} in m=4u+s, and consecutive u. On the explicitly signed shortcut T_s(u)=u/2 (even u), (3u+s)/2 (odd u), a page pair spaced by four is **not** usually a dynamical edge: T_s(u)=u+1 forces u=2−s, while T_s(u+1)=u forces u=1. The dyadic division must use actual parity, not projective adjacency.

## 3. Aliquot weights parameterize a family through 13/20

For the manuscript's dihedral profile, the p=2 scalar contact is 1/2+3/20. Keep the two lower layers on [1,2), and allow the one-layer upper endpoint L to vary in [4,8]. On u∈[1,2), the pair of slots u,2u has weight 1 and contributes 1/2. The added slot 4u joins the first two with total weight 3/4 on [1,L/4). Under dz/z² the total is exactly
```
C₂(L)=1/2+(3/4)(1−4/L)=5/4−3/L.
```
At L=5 the correction is 3/20. This identity concerns the overlap term only: changing L also changes other quantities in the spectral inequality, so it does not automatically improve the height argument.

Now let A_b=σ(3^b)=s(3^(b+1))=(3^(b+1)−1)/2. The normalized adjacent divisor sums R_b=2 A_b/A_(b+1) run
```
1/2 → 8/13 → 13/20 → … → 2/3,
R_(b+1)=4/(8−3R_b).
```
The same contact value is realized at the unique endpoint
```
L_b = 12(3^(b+2)−1)/(7·3^(b+1)+3),
L_(b+1)=(68L_b+144)/(7L_b+60).
```
At b=2 this gives L=5. Thus the equality extends to an exact parametrized family, but the frequency endpoint is **chosen** by the aliquot value, not forced by the original cover. In the divisor measure weighted by d on {1,3,9,27}, the same fraction is 2(1+9+3)/40. Splitting {1,9} from {3} gives exactly 1/2 and 3/20. This partition is another exact realization; the divisor atoms are not the spectral slots. The 20 here is half of σ(27)=40, not the uniqueness mechanism in the separate five-divisor aliquot theorem about n=20.

One can also record the exact unrelated arithmetic arrow s(24)=36: the manuscript's [degree-24 common quotient](https://github.com/eliottcassidy2000/math/blob/149f905a3762d5e88ed46005d40a65e958084544/research/beal-two-cover-shared-dihedral-quotient.md) and degree-36 normal closure do not themselves form an aliquot map. Here σ(24)=60 comes from (1+2+4+8)(1+3). For 1728=2⁶3³, σ=127·40=5080 and s=3352. The shared factor 40 comes from the same ternary divisor local factor; the elliptic j-invariant is not an aliquot invariant.

## 4. The group of order 36 acts on the 3-torsion of j=1728

On the lemniscatic curve E:y²=x³−x take J(x,y)=(-x,iy), so J²=[−1]. On E[3], J has irreducible polynomial t²+1 over F₃; hence the two-dimensional space identifies with F₉ and J acts as multiplication by i. The affine group
```
E[3] ⋊ <J> = F₉ ⋊ <i>
```
is exactly the group of order 36 appearing in the [Beal cover monodromy and Paley(9) dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md). This is an action-level identification: translations are actual torsion translations, and the multiplication by i is the actual CM quarter-turn. See [Silverman, automorphisms of elliptic curves](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=122) for the general j=1728 setting.

The same group is **not** evidence of the same cover. The quotient x([3]P)² has degree 36 and branch orders (4,4,2): multiplication by three is étale in characteristic zero, and x² on E is the C₄ quotient with indices four at zero and infinity and two over one. The Beal Galois closure has orders (4,4,3). One can see the difference within the very same affine group: for g(z)=iz, take h(z)=iz+1 or h(z)=−iz+1. Both pairs generate all translations and the quarter-turn, but gh has order two in the first case and three in the second. Riemann–Hurwitz changes the source genus from one to four. This separates the shared 36-element operation from the actual branching data; it is complementary to the independent non-CM j=3456 fibre in the [rotated level-two chart](https://github.com/eliottcassidy2000/math/blob/02ad350f2a10ceea6d5481dcc6dbc3d9fe31d29c/research/ramanujan-beal-equation-ledger-level-two-and-noncm-marked-fibre.md).
