# Signed tournaments: couple the whole odd-prime Smith growth tail

The [marked Haar radical chain](https://github.com/eliottcassidy2000/math/commit/d6278251a09c16fbc5c650b3c91d1ba69d8f6637) reads *depth* at fixed dimension. Here the clock is the number of vertices. Take one infinite tournament with independent fair orientations and reveal its principal boards, writing A_n for the signed skew matrix. Fix an odd prime p and a depth h≥1. The entire sequence of Smith lists modulo p^h from size N onward can be coupled, with failure probability O_(p,h)(exp(−c_(p,h)N)), to the alternating Haar Smith growth chain initialized at the *actual sign-board Smith list at N*. In the reference chain each appended column is independently uniform modulo p^h and the new diagonal is zero. The result is not for fixed-seed Rule 30 or for dependent carousel masks.

Related marginal universality work: [Quantitative universality for cokernels of matrices with symmetries](https://arxiv.org/abs/2601.09704). We give a direct common-noise comparison for nested principal growth at fixed local precision, not a claim about an unrestricted integral cokernel.

## Literal border observable

Over F_p a border with vector v changes nullity k to k+1 when v is perpendicular to the radical K, and to k−1 otherwise. In a basis splitting the nonsingular alternating block from K, the only remaining border is v restricted to K, giving rank zero or two. Haar has upward probability p^(−k). For signs and p=3 character orthogonality gives the exact upward probability
```
3^(−k) · ∑_(x in K) (−1/2)^wt(x).
```
Thus the ordinary code weight enumerator of the radical supplies the transition correction that rank alone misses. For a general fixed odd p write ρ_j=cos(π/p^j)<1. For any nonzero F_p linear test of v, the absolute Fourier coefficient is at most ρ_1 raised to the support size of the test. Hence if all nonzero radical words have weight ≥δn, the absolute error in the upward probability is at most ρ_1^(δn).

## Two good properties with exponential tails

1. There is δ=δ(p)>0 such that the radical has no nonzero word of weight below δn, except with exponentially small probability. For a fixed x of weight w, use only the n−w equations in rows outside the support. They use disjoint edges and each probability is ≤p^−1+(1−p^−1)ρ_1^w, by character orthogonality. For bounded w this is bounded away from one, and there are only polynomially many x of bounded w. For w≥W with W fixed large the bound is ≤β<1. Choose δ small enough that H(δ)+δ log(p−1)+(1−δ)log β<0, where H is binary entropy in natural logs. A union bound proves the claim. At p=3 one may take δ=1/4: for w≥10 use β=171/512 and H(1/4)+(log 2)/4+(3/4)log β<0; the finitely many smaller weights have polynomial count.
2. For any fixed 0<η<1, the probability of k_n>ηn is exponentially small. Start at j=m=floor(η n), with k_m≤m automatically. A crossing above m prior to n would need an up step from k_j=m. On the distance-good event its conditional probability is ≤p^−m+ρ_1^(δj). Union bound over j=m,...,n−1 and also over the distance failures in that interval. This argument uses the conditional bound on each exposed board, not conditioning on future distance events.

## All Smith digits at once

Over O=Z/p^h, make an invertible congruence U putting the current alternating form in standard paired form; let U_R consist of the k columns corresponding to the nonunit/freely zero part. This standard form follows by bringing an entry of minimum valuation to a first 2 by 2 block and clearing both columns, since that entry divides all others; now recurse. The nonsingular part can be eliminated from the enlarged board without any scalar correction on the new diagonal: it is an alternating self-pairing. Consequently the new Smith list is a deterministic function of the old list and y=U_R^T v in O^k. For Haar v, y is uniform.

For a nonzero character a of O^k, write a=p^r b with b primitive at its remaining precision. The reduction of U_R b is a nonzero vector of the mod-p radical: the columns of U_R are independent mod p and span that radical. On the distance-good event it has at least δn nonzero coordinates. Each such coordinate suppresses the sign Fourier coefficient by at least the factor ρ_h; hence the coefficient has absolute value ≤ρ_h^(δn). Fourier inversion and Cauchy–Schwarz bound total variation from uniform by (1/2)p^(hk/2)ρ_h^(δn). Choose η small enough that (hη/2)log p + δ log ρ_h<0. Outside the two exponentially rare bad events the comparison is exponentially sharp.

At each matched step take a maximal coupling of the new lists; after failure continue the two marginals independently given their own states. The Haar transition depends only on its Smith list, because congruence preserves its uniform border. The bound just proved controls the per-step probability of the first failure against the actual sign-board marginal, including bad boards. Sum it over n≥N. There is no union-bound penalty for the unbounded time horizon. The coupling here begins at the actual list and is not a claim that the initial signed list already has the Haar distribution.

## Exact check and boundary

Enumerated all 1,099 labeled sign boards in sizes 1 through 5 over F_3, all radical vectors and every possible sign border. The weight-enumerator formula matches exactly on each board. The maximal finite deviations from the Haar up probability by size are 1/3, 0, 1/12, 1/9, 1/12, so replacing the physical kernel by Haar at all sizes is false. At p=2 all signs reduce to one, and the error cannot be removed by increasing n; in particular every even sign board is invertible mod 2. Neither this dyadic obstruction nor the odd-prime tail comparison says that a fixed or adversarial sequence of tournament tilings behaves randomly.
