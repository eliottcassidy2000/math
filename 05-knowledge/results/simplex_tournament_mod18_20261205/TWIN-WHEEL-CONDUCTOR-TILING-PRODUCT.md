# The dyadic sandwich, the reflected wheel, and a signed two-tiling product

Sources reread: [older 2/4/6/8 crossing and sandwich work](../pollock_gauss_circle_gap_spectrum_20261129/CROSSINGS-PENTAGON-SANDWICH.md); [exact Eisenstein conductor coordinates](../dyadic_conductor_blue_fibres_20261021/CONDUCTOR_TOWER.md), using [Conrad's conductor sequence](https://kconrad.math.uconn.edu/blurbs/gradnumthy/conductor.pdf); [two-staircase line algebra](TWO-STAIRCASES-LINE-ALGEBRA.md); [Pass's constructive polynomial-packing proof, especially Sections 2–4](https://arxiv.org/html/2610.28627v1) and [tensor-value exposition](https://arxiv.org/abs/2611.09716). The coefficient-selection and transpose ideas transfer; a formal arithmetic circuit exponent is not a prime-density theorem.

## 1. Exactly what the first three boards do

For the center m=2^r, its flank divisible by three is M_r=2^r−(−1)^r. Its valuation is
v3(M_r)=1+v3(r).
For r even apply lifting the exponent to 4^(r/2)−1, and for r odd to 2^r+1. Thus if the divisible flank is a pure prime power it must be 3^(1+v3(r))≤3r. For r≥4, 2^r−1>3r, so it has a coprime-to-three cofactor of size at least (2^r−1)/(3r)>1. This reproves the sharp dyadic cutoff directly from the same 3-adic observation for all levels:

| center | flanks | reading |
| --- | --- | --- |
| 2 | 1,3 | unit boundary, not twin primes |
| 4 | 3,5 | genuine twins |
| 8 | 7,9 | prime-power boundary, not twin primes |
| 16 on | one side has a factor 3 and another prime factor | no dyadic pair of prime-power flanks |

The Eisenstein conductor groups at 2,4,8 are 1,C2,C2×C2. At 16 they become C4×C2, the first non-Boolean carry; the old shore exchange cannot lift because the image of the order-two elements changes. The two towers share a cutoff, not a proof of one another. One detects an extra factor of an integer, the other detects the order of a lift of an ideal class. For all even centers, not necessarily dyadic, 4 is the only genuine twin center outside multiples of 6. Beyond it, writing m=6k gives the two flanks 6k−1,6k+1. The old geometric-mean square lift m↦m² still packages both flanks as (m−1)(m+1); its semiprime test is exact for m≥4 but is not an asymptotic estimate.

## 2. What comes in pairs beyond the cutoff

Let W be a squarefree wheel of primes ≥5. Use the residues k for which gcd((6k−1)(6k+1),W)=1. For each prime ℓ|W, the two sides exclude precisely k=±6⁻¹ modulo ℓ. The paired center filter therefore has exactly ∏(ℓ−2) states. Negation exchanges the two signs up to a global minus; it fixes just k=0 on the odd wheel, so the other admissible centers are reflected pairs.

At W=35 the local sets are {0,±2} modulo 5 and {0,±2,±3} modulo 7. Thus 15=1+7·2 is a 3×5 grid. If choose inversion-equivariant labels for the local sets, this also identifies the 15-state wheel **as a set with involution** with the nonzero elements of F16 under inversion, C3×C5. The admissible center set is not a multiplicative group of residues, and neither this matching nor its 15 states prove a primality revival.

For the dyadic lift mod 2^a W, a≥1, CRT separates two-adic address from the odd-wheel constraint. There are two fixed centers for negation: 0 and 2^(a−1)W. At the next doubling:
- the two lifts of zero are both fixed;
- the two lifts of the other fixed center are exchanged;
- each old nonfixed pair lifts to two nonfixed pairs.
In particular at 70 there are two sheets of 15, each with a fixed point and seven reflected pairs. This is the actual binary refinement law for paired residues. Primality itself does not inherit it: 38 and 67 are opposite mod 35 and both on the wheel, but their flanks are 227,229 (both prime) and 401,403 (403=13·31).

A stronger warning: fix a finite wheel, an admissible initial residue, and finitely many offsets that are admitted from it. Choose a distinct fresh prime >3 for each side and offset one wants to make composite. The equations on the initial center address are independent CRT conditions with 6 invertible. Arbitrarily large positive solutions then keep the old wheel pattern while forcing all those requested flanks composite. This explains why preserving more finite paired tiles does not automatically prove a twin prime.

## 3. A two-tiling product whose exceptional entries are exactly 3t±1

For σ=±1 put
A_σ(x,y)=[gcd(6(y−x)+σ,W)=1], for x,y in Z/W.
Then A_−=A_+ᵀ. These are two sign masks, not a tournament complementary line: transpose pairs can both pass or both fail. Ordinary product contracts the same middle residue, not an arbitrary member of a quotient. For t=z−x:
(A_σ A_τ)(x,z)=∏_(ℓ|W) (ℓ−2+[ℓ divides 6t+σ+τ]).
The proof is direct. At a prime ℓ, the constraints on middle difference k=y−x exclude k=−σ/6 and k=t+τ/6; the forbidden values coincide iff ℓ|6t+σ+τ. CRT then multiplies the independent counts.

Consequences:
- same-sign squares are controlled by the wheel factors of **3t+1 or 3t−1**;
- opposite-sign products are controlled by factors of **t**;
- the diagonal of A_+² counts the actual paired **sieve** states 6k±1 after replacing the second 6(−k)+1 by its negative. The diagonal of A_+ A_+ᵀ counts the larger single-flank state set.
For W=35 these are 15 and 24. Each whole factor profile has possible values 15,18,20,24; the three channels put those values at different addresses. I verified every entry by direct sums for W=5,35,385.

The local wheel matrices are J minus a translation. More generally for a word of r signs with sum S, the entry at difference t is
∏_(ℓ|W) ( ((ℓ−1)^r−(−1)^r)/ℓ + (−1)^r [ℓ | 6t+S] ).
Indeed write each local middle increment as a shifted nonzero residue, and convolution by all nonzero residues has eigenvalue ℓ−1 on the constant mode and −1 on each other character. Thus the product retains the sign count, not their order. For actual prime data in an interval (instead of wheel bits), the coefficient of z^(m+s) in (∑_k f_−(k) z^(m−k))(∑_j f_+(j) z^j) counts the pairs at the exact gap 6s+2. This is a useful simple instance of the polynomial-packing lesson: expose the middle or gap address before summing, rather than infer coincidence from two separate marginals. The special circulant family needs only its factor formula, not a generic dense matrix-multiplication algorithm.

## 4. What 9/4 measures here, and one way to retain the lost order

The two-sign sheets are residues 1 and 5 mod 6; there are three odd classes before the 3-sieve (1,3,5). For two independent tile addresses that is exactly 9 raw ordered cells versus 4 retained cells. This **9/4 is a state-space ratio**, not the matrix multiplication exponent. The signed shortcut maps F_σ(x)=(3x+σ)/2 give a second exact 9/4: two odd steps have that slope.

These two exact ratios do not give a dynamical conjugacy. Over every odd wheel A_+ A_−=A_− A_+ (circulants commute). But the two affine Collatz words have different corrections:
first plus then minus gives (9x+1)/4,
first minus then plus gives (9x−1)/4.
Their actual consecutive-odd legal starts are x=3 and x=1 mod 4 respectively. Thus the products agree in **every** wheel yet the words are different both as affine maps and as integer parity cylinders.

An exact repair is to carry the companion matrices M_σ=[[3,σ],[0,2]] on the same tagged word, in functional composition order. One may store the product as a Kronecker product of the commuting wheel block and the ordered 2×2 carry. It reads the affine numerator and division scale separately; the first r branch choices additionally select the legal start residue modulo 2^r. This is the transferable idea behind keeping the two tilings and their seam: separate the part that may be symmetrized from the part whose order matters. It is a verifier for a word, not a selector forcing primality or Collatz descent.
