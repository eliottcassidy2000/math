# The Paley 32-count comes from X₁(16)

The [genus-two trace in the marked Paley triple test](paley_three_probe_order32_genus_two_20261210.md) is not a new unidentified curve. Up to its displayed sign twist, it is the classical modular curve X₁(16). For p≡3 mod 4, put

    a_p = p+1 − #X₁(16)(F_p).

Then the number of normalized square parameters t≠1 with 32 dividing #E_t(F_p), E_t: y²=x(x+1)(x+t²), is exactly

    (p−7−2a_p)/8 − 1_[p≡15 mod 16].

In particular its small boundary correction depends only on p mod 16. The moduli interpretation has an order-two cover that explains why this same trace appears twice: over Q,

    J₁(2,16)  ~  J₁(16)² × J₀(32),

where ~ denotes isogeny. It follows also that X₁(2,16) has 8 rational cusps over F_p if p≡3 mod 4 but p≢15 mod 16, and 16 rational cusps over F_p if p≡15 mod 16. The assertions concern this marked family and do not infer the behavior of unmarked tournament counts.

## Fixed curve and the boundary digit

The standard affine model of X₁(16), given for example in [Krumm’s thesis, §2.6](https://openscholar.uga.edu/nanna/record/18468/files/krumm_david_201305_phd.pdf?registerDownload=0&version=1&withMetadata=0&withWatermark=0#page=24), is

    y²=x(x²+1)(x²+2x−1).

For κ=χ(2), the previous count used the affine character sum A_κ of C_κ: y²=x(x²+1)(x²+2κx−1). The substitution x↦−x gives A_(−1)=χ(−1)A_1=−A_1 for these primes. Thus κA_κ=A_1=−a_p even when κ=−1. This fixes a single curve over Q for both families of primes.

The previous boundary correction was (1+χ(1+w))/2 when χ(2)=1, with w²=2 and w itself a square. Since w(1+w)=2+w, the character is χ(2+w). In this case p≡7 mod 8. Choose a primitive eighth root ζ in F_(p²) with ζ+ζ^(-1)=w; replacing ζ by −ζ flips this trace, so either choice of w is available. Choose ξ of order 16 with ξ²=ζ. Then 2+w=(ξ+ξ^(-1))². For p≡15 mod 16 Frobenius fixes this square root; for p≡7 mod 16 it negates it. The root is nonzero in either case. This proves that the boundary term is exactly the indicated p mod 16 digit.

## The level-32 moduli change

Use Y₁(2,16) to denote smooth elliptic curves E with a point P of exact order 16 and a point Q of order 2 independent of P; see [the Derickx–Sutherland model conventions](https://math.mit.edu/~drew/X1mn.html). Send (E,P,Q) to the quotient E'=E/<Q>. For the dual isogeny ψ:E'→E choose a lift R of P. Then [2]R is the image of P in E', of exact order 16; equivalently R has exact order 32. Its other lift is R+16R=17R, since 16R generates ker ψ. The unordered generator class {R,17R} is therefore canonical. Conversely, given E' and that class, quotient by <16R>. The image of R is P of order 16, and Q is the nonzero kernel point of the dual. This Q is independent of P since 8P maps by the dual to 16R≠0. The constructions are inverse and respect isomorphisms and descent, so this identifies the modular curve over Q with the intermediate level-32 curve for H={1,17} (or ±H in the effective diamond group).

The differentials of that curve are the weight-two cusp forms at level 32 with even diamond characters trivial on H. They contain the full level-16 oldspace from S₂(Γ₁(16)), with two degeneracy copies. That space has dimension four by the usual oldform decomposition: the level-16 space has dimension two, and no forms occur at a lower divisor of 16 since X₁(8) has genus zero. They also contain the one-dimensional trivial-character space from X₀(32), independent of the oldspace because X₀(16) has genus zero. The curve X₁(2,16) has genus five ([Derickx–Etropolski–van Hoeij–Morrow–Zureick-Brown, §6.5](https://par.nsf.gov/servlets/purl/10310036#page=21)). Hence the old degeneracy maps and the level-32 trivial-character map account for all differentials. Their dual maps give the isogeny above; alternatively this follows from the modular Jacobian decomposition. The elliptic curve J₀(32) is isogenous over Q to y²=x³−x (see [the modular parametrization of conductor 32](https://www.intlpress.com/site/pub/files/_fulltext/journals/cjm/2014/0002/0001/CJM-2014-0002-0001-a004.pdf#page=7)). Its trace is zero at p≡3 mod 4, by pairing x with −x. Thus #X₁(2,16)(F_p)=p+1−2a_p.

## Multiplicity of the Paley normalization

For p≡3 mod 4, a full-2 curve admitting a point of order 16 has exactly one divisible nonidentity 2-torsion point. Indeed its 2-primary group is C₂×C_(2^r) with r≥4 by the Weil pairing obstruction to two independent order-four points. This intrinsic source gives our unique marked zero root. The two remaining roots can be ordered in two ways; after scaling by a square to make the first one −1, the two normalized parameters are t and 1/t, with t selected square. They are different because t≠1 and −1 is nonsquare. These are the only normalized representatives: any isomorphism preserves the marked zero and sends the other two roots to each other or to themselves. In particular an automorphism is only ±1, since a nontrivial swap would require t=t^(-1).

On each such curve there are 16 choices of P of order 16 and 2 independent choices of Q. Quotient by ±1 gives 16 isomorphism classes of marked pairs per curve, or eight per normalized t, since each curve has exactly two t. These marked objects have trivial automorphisms, so the finite-field noncuspidal count is exactly eight times the number counted by the Paley formula. Subtraction from the projective modular trace gives the claimed cusp counts.

This route obtains the count without assuming that a model of X₁(16) alone parametrizes full rational 2-torsion: the additional mark genuinely changes the curve. It also explains why the auxiliary trace is modular rather than a generic genus-two fluctuation.

## Three historical controls

- The [modular V₄ affine lift](../../01-canon/theorems/THM-2595-modular-v4-affine-lift-dichotomy-and-six-vertex-tournament-no-go.md) distinguishes quotient data from actual lift compatibility. Here the dual-isogeny lifts form the `{R,17R}` class; selecting a single lift without that quotient would impose an unwarranted rationality condition.
- The [weight-twelve Prym calculation](../../01-canon/theorems/THM-4230-exact-weight-twelve-cyclotomic-prym-planar-jacobian-squeeze.md) separates a Jacobian degree allowance from an actual marked map. Here the geometric correspondence is supplied first; the dimension five check only shows that its modular factors exhaust the Jacobian.
- The [base-12 Kaprekar cycle](chanpak_kaprekar_decimal_20261123/BASE12-CYCLE.md) has different labeled and unlabeled closure costs. Similarly a normalized root parameter, an unmarked elliptic curve, and a fully marked modular point have different multiplicities; this is why neither t-counts nor curve counts should be identified with the open modular point count without the factor.
