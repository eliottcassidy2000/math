# Minimum-cost phase tails: a critical real–ternary stationary-measure obstruction

2026-12-24. Follow [physical phase-weighted minimum-tail pruning](https://github.com/eliottcassidy2000/each-problem/commit/c815bbaa7f6f652f315cc252062f37570cf3222d). The open question is whether the decreasing surviving mass M_d for a fixed negative-cycle exit bank tends to zero. This note gives a structural necessary condition for a positive limit in terms of a *joint* real and 3-adic stationary law. It does not determine that law's measure class.

## 1. A critical two-place random affine law

Work on G=R×Z_3 with product Haar measure m (real Lebesgue and normalized 3-adic Haar). Both coordinates receive the same iid fair symbol E(x)=x/2 or O(x)=(3x+1)/2. In the real coordinate the mean log slope is (1/2)log3−log2<0, and in the ternary coordinate the random slope is contracting by a factor 1/3 at each odd symbol and isometric at even symbols. Reversed finite products of the two iid affine maps thus give a convergent perpetuity in G: the sum of affine translations times preceding products converges absolutely in R and in Z_3. Initial points disappear as depth grows. By reversal symmetry of each finite iid word, the forward distribution from any fixed initial point or finite mixture converges weakly to that same unique stationary probability ν. Uniqueness for arbitrary initial laws follows by coupling with the same products and tightness (the difference product tends to zero almost surely).

The ternary marginal is exactly the geometric-run Syracuse stationary random variable described in [Tao, Almost all orbits of the Collatz map attain almost bounded values, Remark 1.13](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/almost-all-orbits-of-the-collatz-map-attain-almost-bounded-values/1008CC2DF91AF87F66D190C5E01C907F). Grouping the reversed sequence into geometric waits between odd symbols yields the series sum 3^j 2^(-a_1-...-a_(j+1)). The new object here keeps its real coordinate using the same symbols, not independent marginal copies. Both maps have *the same joint Haar Jacobian 1/2*: E scales only real size, while O multiplies real size by 3/2 and ternary volume by 1/3. This is critical: symbol entropy log2 equals joint volume contraction.

## 2. Positive survivor mass forces absolute continuity

At reduced denominator 2^d every endpoint in the phase bank is the diagonal point (p/2^d,p/2^d) with p odd. The original phase word probabilities are w_j/2^(d−1), with fixed positive w_j summing to one across the finitely many exit phases. Thus the full endpoint distribution ν_d converges to ν by §1 (the initial phase distribution is just a finite mixture).

Retain only one minimum-cost word per endpoint, as in the exact sieve. Its surviving subprobability η_d is dominated by ν_d and each atom has weight at most w_max/2^(d−1). For a bounded interval I and any fixed ternary residue class r mod3^k, integer CRT gives

    # {odd p: p/2^d ∈ I, p/2^d ≡ r mod3^k}
       <= 2^(d−1)|I|/3^k + 1.

Consequently η_d(I×(r+3^k Z_3)) ≤ w_max m(I×(r+3^k Z_3))+w_max/2^(d−1). Tightness of ν_d implies tightness of η_d. Any subsequential weak limit η is dominated by ν and by w_max m: use bounded open rectangles and Portmanteau, then the product-measure generating algebra. Its mass is the limit of the corresponding M_d. In particular if M_d has a positive limit (or just positive limsup), ν has a nonzero absolutely continuous part. **If ν is singular on the joint real–ternary space, then M_d→0 for every fixed finite phase bank of this form.** Separate marginal absolute continuity cannot decide this.

## 3. The only absolutely continuous alternative is a uniform measurable tile

Each affine map is injective, with constant nonzero Haar Jacobian, so maps absolutely continuous measures to absolutely continuous measures and singular measures to singular measures even for O's proper ternary image. The Lebesgue decomposition of the stationary equation therefore shows that each nonzero component, normalized, is stationary. Uniqueness makes ν either wholly singular or wholly absolutely continuous.

Suppose ν=f m. Write f_E=f composed with E^-1 on G and f_O=f composed with O^-1 on its image, zero elsewhere. Since both Jacobians are 1/2 and symbol weights are 1/2, the stationarity equation is f=f_E+f_O with no prefactor. Choose the integrable strictly subadditive concave function φ(t)=t/(1+t), t≥0. The change of variables gives

    integral φ(f_E)+integral φ(f_O) = integral φ(f).
    integral φ(f_E+f_O) = integral φ(f).

Strict subadditivity at positive arguments forces f_E f_O=0 almost everywhere. Thus the two images of the support of f are disjoint up to null sets, and for ν-almost every x, f(E x)=f(x) and f(O x)=f(x). Each positive-mass density superlevel therefore supports a normalized stationary probability by this forward preservation of its indicator; uniqueness forces its ν-probability to be one. All rational superlevels have probability zero or one, so f is a constant c>0 ν-almost surely, hence c on its Haar-essential support and zero elsewhere.

Equivalently there is a measurable finite positive-volume S⊂G such that, up to Haar null sets,

    S = E(S) ⊔ O(S),    ν = m restricted to S / m(S).

Conversely any such finite-volume measurable tile gives a stationary absolutely continuous law by the same Jacobian calculation. It need not be bounded in the real direction. This is an exact dichotomy, not a claim that a tile cannot exist. A positive limit M_d would imply the uniform-tile alternative. Even existence of a tile alone would not prove a positive phase survivor limit for the exceptional rational starting points.

## 4. Research frontier

A tempting next step is to seek two compositions whose transported tiles necessarily overlap in positive product Haar measure. Equal word slopes give normalized translations in the diagonal discrete arithmetic lattice, so the simplest arbitrarily-small-translation argument does not follow: a nonzero rational C/3^k cannot be simultaneously arbitrarily small in real and 3-adic absolute values. Likewise dimensional entropy equality by itself proves no overlap. A valid obstruction must use the actual different-slope affine transport, exact lattice occupancy, or another genuinely joint invariant.

Archive lenses: [seventeen and modular generators](https://github.com/eliottcassidy2000/math/commit/70eba323f25df04a74927e248e9a21754b98296f), [folded-cube register rigidity](https://github.com/eliottcassidy2000/math/commit/8e373952a59a81d1334814aafef25bf17d232b8d), [hierarchical separated clocks](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee). The product Haar determinant here is a literal arithmetic local/global bridge, not actual shtuka geometry. No proof of M_d→0 or ordinary Collatz follows.
