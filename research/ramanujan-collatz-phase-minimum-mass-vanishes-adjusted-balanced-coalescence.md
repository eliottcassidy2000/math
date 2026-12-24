# The minimum-cost tail bank vanishes: adjusted balanced coalescence, with sharp power exponent

2026-12-24. This resolves the formal phase-minimum mass limit left open by [the physical phase-weighted sieve](https://github.com/eliottcassidy2000/each-problem/commit/c815bbaa7f6f652f315cc252062f37570cf3222d), not the ordinary Collatz conjecture. Main external input: the ordinary balanced-coalescence theorem for every fixed integer shift, including its quantitative square-root estimate, [Petojević–Tamura, arXiv:2611.39424v1, Proposition 11.10 and canonical-residue coalescence bound, citing Duran and Leen for the standard case](https://arxiv.org/html/2611.39424v1). For Haar X in Z_2 and every integer c, X and X+c almost surely meet at the same physical time with equal odd counts; failure by time h is at most C sqrt((1+log(2+|c|))/(h+1)). We do not presume convergence of individual positive integers.

**Theorem.** For each fixed finite negative-cycle exit bank of the stated form, phase-weighted minimum-cost mass M_d tends to zero. Quantitatively,

    c d^(-1/2) <= M_d <= C (1+log d)^(3/2) d^(-1/2).

Constants may depend on the fixed bank. Thus log M_d/log d→−1/2. The upper bound keeps the exact effective cost and common rational endpoint; the lower bound is the source's fixed-odd-count injectivity. This bounds a necessary conditional test given the specified negative-cycle repeats (the required repeat count grows with d). It does not exclude all infinite tapes or prove every positive seed descends.

## 1. Pair construction at a single exit phase

At one exit phase the rational starting point is p/2, p odd (possibly negative). Choose X Haar in Z_2 and Y=(X+p)/3, also a 2-adic affine bijection. Use ordinary shortcut parity on both 2-adic integers. At time h write

    X_h=(3^k X+C_X)/2^h,  Y_h=(3^l Y+C_Y)/2^h.

If they meet when l=k+1, cancellation of the X terms gives C_X−C_Y=3^k p. But the actual formal rational endpoints of the two parity words starting from p/2 are

    (3^k p/2+C_X)/2^h,  (3^l p/2+C_Y)/2^h.

They coincide by the same identity. The Y-word has one additional odd move at equal length, hence strictly lower cost by L (fixed negative-cycle length). It is a competitor in the literal formal tail bank with the same initial phase; no parity is assigned to the rational state itself. Once this adjusted meeting occurs, both parity words can continue identically and the cheaper certificate persists forever.

More generally at reduced denominator 2^b with odd numerator p, choose T=ord_(2^b)(3), with T=1 for b=1. Set Y=3^(−T)X+(1−3^(−T))p/2^b. The offset belongs to Z_2 by the order congruence. Adjusted meeting with l=k+T similarly gives the same formal rational endpoint and saves LT. For the quantitative result we need only b=1.

## 2. Align the odd counts, then use balanced coalescence

Let e_t=l_t−k_t−1. Conditioning on the first t reference parity bits, X_t is Haar in Z_2, because on its named parity cylinder the forward map is an affine bijection onto Z_2. The companion relation has the form Y_t=3^(e_t)X_t+B_t, B_t in Z_2 rational (powers-of-3 denominator permitted). The next parities disagree precisely when B_t is odd, independent of the next fair reference parity bit. At disagreement e_t takes +1 or −1 with equal probability; at agreement it stays unchanged. Thus at successive disagreement times the adjusted exponent is a fair simple symmetric walk started at −1, stopped at zero.

There is no positive-measure terminal infinite agreement at a nonzero exponent. Identical remaining parity vectors force X_t=Y_t by the ordinary parity-vector bijection. A fixed nonzero-exponent affine relation admits at most one such 2-adic X_t, a conditional Haar-null event. Take the countable union over finite prefixes. Therefore if alignment has not occurred, disagreements continue almost surely, and the exponent walk reaches zero almost surely. Call its physical hitting time τ.

At alignment, the relation is Y_τ=X_τ+B_τ with B_τ an ordinary integer. Indeed at e_t=0 the explicit offset is

    B_t=(3^(l_t−1)p+C_Y−C_X)/2^t.

Since l_t=k_t+1≥1 its numerator is an integer, and 2-adic integrality makes the quotient integral. Conditional on each finite reference prefix ending at τ, X_τ is Haar. Apply the cited balanced integer-shift theorem at shift B_τ: it almost surely joins, with the adjusted odd gap remaining zero. The case B_τ=0 joins already. This proves almost-sure existence of a finite strictly cheaper same-phase word. The decreasing minimum-tail events then have probability tending to zero separately on each fixed phase, hence M_d→0 after the physical mixture.

## 3. Quantitative alignment bound

At e≠0 the conditional probability of at least u more agreements is the probability X_t≡Y_t mod2^u, because identical u-bit parity words are exactly congruence mod2^u. The affine congruence has Haar mass at most min(1,2^(v2(3^e−1)−u)). For negative e the valuation is the same as for |e|. Factorization gives v2(3^e−1)=1 for e odd and 2+v2(e) for nonzero even e. Before m disagreement steps we have |e|≤m+1, so probability of at least u more agreements is uniformly at most 4(m+1)2^(-u).

For a horizon t take u=ceil(5 log₂(t+2))+5 and m=floor(t/(u+1)). Unless any waiting interval before the m-th disagreement exceeds u (union bound O(t^−2)), the exponent walk either reaches zero or has taken m independent fair steps by time t. The first-passage tail from −1 for the simple symmetric walk is O(m^−1/2) by reflection/binomial counting. Thus

    Pr(τ>t) <= C sqrt(log(t+2)/(t+1)).

Small horizons are absorbed into the constant. The argument stops waiting intervals at alignment, so no assumption on the wait law at zero enters.

## 4. Price the subsequent balanced join

At e_t=0 the integer B_t above satisfies log(2+|B_t|)≤C_p(t+1): both prefix numerators are bounded by 3^t, and odd counts by t. For total horizon H and τ≤H/2, conditional failure of the balanced join before H is bounded by C_p sqrt((τ+1)/(H−τ+1)) from the cited theorem. On τ>H/2 use the alignment tail. The truncated expectation of sqrt(τ+1) is O((1+log H)^(3/2)), by integrating Pr(τ>t)/(2sqrt(t+1)); the integrand is O(sqrt(log(t+2))/(t+1)). Hence failure of the cheaper formal receipt by H is O_p((1+log H)^(3/2)/sqrt(H)). Apply this separately to the finitely many phases, then the exact weights. The source's lower bound by the central binomial coefficient proves the stated power exponent.

## 5. Interpretation and remaining gap

The finite discrete-log local obstruction shows one cannot assume short suffix collisions at a large reduced denominator. Our proof fixes one starting phase and alters the whole continuation via a nontrivial affine 2-adic companion; the adjusted meeting time can be arbitrarily long. It does not contradict the exponential local horizon. This also bypasses rather than solves [the critical real–ternary Haar tile dichotomy](https://github.com/eliottcassidy2000/math/commit/1f99bac98c10ac6bb44bd58f5214e282f6d83bac): singularity was sufficient for M_d→0, not necessary.

Archive lenses: [first-entry basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [source-preserving retries](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session97_overnight_arithmetic_carriers_20261029/controllers/SOURCE_PRESERVING_RETRIES.md), [exact-time congruence transfer](https://github.com/eliottcassidy2000/math/blob/2d0e3384419d0bd0b5cc9ea14fcdac7411b2cd2c/research/euler-collatz-exponential-first-hit-full-congruences.md). The missing step toward ordinary Collatz is to control the particular physical positive tape or exclude it before the permitted macro-height budget. Haar almost-sure exclusion, even at this sharp power exponent, cannot guarantee either.
