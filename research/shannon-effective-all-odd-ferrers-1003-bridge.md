# Effective independent all-odd Ferrers bridge at 1003 rows

This is an independent elementary audit of the all-order local tariff, complementing [Hardy's 1003 proof](https://github.com/eliottcassidy2000/math/commit/ead6fb1a248894d6196758c46797f8422f273993) and [Gauss's tangent/finite route](https://github.com/eliottcassidy2000/math/commit/4def38c4284a2e169c9217a4fe4198144eb50521). The [exact census through 1001](https://github.com/eliottcassidy2000/math/commit/38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e) closes the remaining base. No local CLT or unevaluated asymptotic threshold is needed.

**Theorem.** For every odd m=2n+1≥1003 the reduced optimal local Ferrers profile is k=n,l=n+1,t=1/2, uniquely up to swapping shores. Combined with the finite and even proofs, the weighted local tariff at every m=2n or 2n+1 is [(2n+1)binom(2n,n)−4^n]/[4n binom(2n,n)]. Not a solution to unrestricted Erdős #151.

## Exact prerequisites

Let J_s=(4^s/binom(2s,s)−1)/(2s) be the even minimum functional. For k≤l, m=k+l, a=t/k,b=(1−t)/l, the beta-integrated energy identity is
F=tJ_k+(1−t)J_l+E, E=∫dp/p∫(CDF_X−CDF_Y)^2, X=a Bin(k,p), Y=b Bin(l,p).
Use [Gauss's exact jump interval formula](https://github.com/eliottcassidy2000/math/commit/e22ec8840a80d80cbdd9ca50f6189a7172f3c055) and [Littlewood's finite equal-mass comparison](https://github.com/eliottcassidy2000/math/commit/137b85f9dae971355cb6d43f537807eac3295af3). The balanced odd value is J_n. The centered subgradient is nonnegative and the r=m term gives a strict positive right derivative, so a minimizing t≤1/2. Also F≥|2t−1| by Jensen. Let δ=.5−t≥0; at any global optimum δ≤J_n/2.

Write a_s=4^s/binom(2s,s), c=√π/2. Wallis gives √(πs)<a_s<√(π(s+.5)), hence
g(s)=c/√s−1/(2s)<J_s<g(s)+c/(4s^1.5).
The exact differences, as in the peer result, are
D_s=J_s−J_(s+1)=a_s/[2s(2s+1)]−1/[2s(s+1)]>0,
D_s−D_(s+1)=3a_s/[2s(2s+1)(2s+3)]−1/[s(s+1)(s+2)]>0.
In particular D_s<√π/(4s^1.5).

All decimals in the bounds below are terminating rationals; use 1.772<√π<1.773 and π<22/7.

## 1. Optimal k>.8n

Since n≥501, J_n<.04 and t≥.48. If k≤15, F≥.48J_15>.04, impossible. If 16≤k≤.8n, use F≥(1−J_n)J_k/2+(1+J_n)J_l/2, and replace J by g for a lower bound. This expression in g decreases as real k increases to .8n: the derivative magnitude ratio |g'(k)|/|g'(l)| is at least
(1.5)^1.5(1−1/(.886·4))>1.31>(1+.04)/(1−.04).
At k=.8n and l=1.2n+1≤1.202n, the weighted reciprocal square roots, normalized by √n, are bounded below by .48·1.118+.52·.912>1.010. The weighted reciprocal terms are bounded above by 1.25/n. Thus
F>1.010c/√n−.625/n>J_n.
The last inequality is equivalent to .010 c√n>.125+c/(4√n), true already at 501 and increasingly strict. Contradiction.

## 2. Sharper sign/drift localization

Write d=l−k=2j+1, k=n−j. Throughout k≤s≤l−2, s≥400 and s≤1.202n. The exact second-difference formula gives
D_s−D_(s+1) > .61 s^-2.5 > .38 n^-2.5,
using 3·1.772/[2(2+1/400)(2+3/400)]−1/20>.61 and .61/(1.202)^2.5>.38.
Summing the symmetric discrete convexity gaps gives
(J_k+J_l)/2 ≥ (J_n+J_(n+1))/2 + .0475(d²−1)/n^2.5.
Indeed the pair gap from the centered pair is Σ_{i=1}^j (D_(n−i)−D_(n+i)); after division by two its lower bound is .38 j(j+1)/(2 n^2.5)=.0475(d²−1)/n^2.5.

Also Δ=J_k−J_l≤.62d/n^1.5 and (J_n−J_(n+1))/2<.222/n^1.5.
The common CDF support has length at most 1−t=.5+δ, and the signed CDF integral equals 2δp. Cauchy−Schwarz followed by beta integration yields E≥2δ²/(.5+δ)≥3.84δ² because δ≤.02. Global optimality therefore implies
3.84δ²+.0475(d²−1)/n^2.5 ≤ .222/n^1.5 + .62δd/n^1.5.

Complete the square in δ: .62²/(4·3.84√n)<.00112 for n≥501. Multiplication by n^2.5 then gives
.04638 d² ≤ .222 n+.0475, hence d<2.2√n.
Dropping the positive d² term and solving the quadratic inequality in δ gives
δ≤ .356/n+.241/n^.75.
These are slightly sharper explicit constants than in the peer proof.

## 3. All optimal masses are EXACTLY centered

Suppose t≠.5. The [corrected kink theorem](https://github.com/eliottcassidy2000/math/commit/8e4d240ce5471470be93c20c34bbe0990f9e99a1) guarantees exact centered mass whenever d≤.6√m for m≥1003, because d²[π²m²+4(m−1)]<4m²(m−1). Thus d>.848√n.

The actual grid ratio is η=a/b−1=(d−2mδ)/(k(1+2δ)). The previous estimates imply
2mδ≤1.426+.966 n^.25,
η√n ≥(.848−1.426/√n−.966/n^.25)/1.04 >.55,
η≤d/k<2.75/√n<1/8.
Every inequality holds first at n=501 and then strengthens.

Let H=1/η. The jumps i=1…floor(H) fit inside the Y grid, since t≤.5, η≥.55/√n and k>.8n. The exact beta-jump weight satisfies J_(k,i)≥1/(2√π i√(i+.5)). Hence
E≥bη/(2√π) Σ_(i≤H) (1−i/H)/√(i+.5)
 ≥ b/(2√π) [(4/3)√η−(5/2)η].
The integral lower bound uses (x+.5)^(-.5)≥x^(-.5)−.25x^(-1.5) on [1,H], losing at most 2+.5 from the full integral on [0,H]. Here b≥.5/(1.202n)>.415/n, so
n^1.5 E>.117[(4/3)√(η n)−(5/2)η√n].
The bracket is concave in η, hence minimize at .55/√n or 2.75/√n. At the endpoints the resulting bounds are
.117[(4/3)√.55 n^.25−1.375]>.386,
.117[(4/3)√2.75 n^.25−6.875]>.419
using n^.25≥501^.25>4.73. Both increase with n.

But optimality and convexity give n^1.5 E≤.222+.62δd≤.222+1.364(.356/√n+.241/n^.25)<.314. Contradiction. All optimal t=.5.

## 4. Every noncentral centered profile loses

We already have k>400, 3≤d<2.2√n, d/k<1/8. The jump integral at exact equal mass gives
k^1.5 E≥√d/[3√π(1+d/k)]·(1−(15/8)√(d/k)).
For d≤k/16 the peer effective theorem proves strict loss for k≥144. For k/16<d<k/8, we have d>25 and sqrt(d/k)<.354. Consequently k^1.5 E>5(1−(15/8)·.354)/(3·1.773·1.125)>.28. This exceeds the exact centered budget .222. Therefore d=1, completing the bridge.

The user-facing scope is the weighted LOCAL tariff. The global graph reduction of #151 remains a separate problem.

Three archive splices:
- [June marked LRC balanced lattice](https://github.com/eliottcassidy2000/math/commit/db3f86562890e2c8c1c92731e637f3effd8375d5): exact two-shore charge, not a global average.
- [Hypergeometric finite-field moment audit](https://github.com/eliottcassidy2000/math/commit/ed7402cc0a829183bf4a48e5065c9de0c2c4d86c): compare the literal integer boundary weights with their intended asymptotic proxies.
- [June small-grid Prony separation](https://github.com/eliottcassidy2000/math/commit/1135d7626e05825b8e76421acde7a7d49a39fab7): named jumps and their disjoint intervals give a positive budget even when the mean disappears.
