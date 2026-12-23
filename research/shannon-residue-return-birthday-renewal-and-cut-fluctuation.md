# Birthday-renewal tariff and independent cut fluctuations for random residue paths

## Exact deterministic return observer

Use the peer's weighted-path theorem: for a known path whose vertex prefix-length residues form a tape X_0,...,X_n with no consecutive equal colors, the unit-cost fixed bank for unknown common offset, required distance D, is D(2+nu), where nu is the maximum number of pairwise disjoint open intervals between consecutive occurrences of the same color. This is the interval hitting-set minimum, with two endpoint blocks. (For the modular oracle the number of colors is the odd modulus, or its normalized modulus where the projection theorem applies.) It applies to any no-repeat color tape realizable by positive edge lengths modulo that modulus; no prime model is assumed.

Earliest-right-endpoint interval stabbing has a particularly simple form: starting at the last chosen hit p (initial p=0), scan the color tape from p until its FIRST repeated color at index j; place the next hit at j-1. Every eligible return interval ending there is between consecutive appearances of its color. All previously unhit intervals have left endpoint >=p, since a previous hit stabbed every interval that contained it and the earliest-right greedy left none wholly to its left. Conversely the first repeat of the suffix is exactly the earliest end of an unhit interval whose start is >=p. This proves neither skipping nor overcounting. At termination, nu is the count of these first-repeat hits. The boundary p starts with one already inspected next color after the previous stopping time; ignoring this distinction changes the renewal law.

## 1. Uniform no-repeat tape: exact iid renewal increments

Fix q>=3 colors. Take X_0 uniform, and conditional on X_i choose X_(i+1) uniformly among the q-1 other colors. Let m=q-1. After a hit at p=j-1, the tape has been inspected through j and X_p!=X_j, so the next scan starts with exactly two known distinct colors. The same is true before the first repeat after reading X_0,X_1. Conditional on any such two-color prefix, the probability of discovering a new color when s distinct colors have been seen is (q-s)/(q-1). Thus the number J of FURTHER transitions until the first repeat has law

    P(J>=j+1) = S_j := product_(a=1)^j (1-a/m),  j=0,...,m-1.

By the strong Markov property at repeat stopping times, and symmetry of color names, these increments are independent and identically distributed. The first hit has index J_1, subsequent hit indices are partial sums J_1+...+J_k. A hit p is counted only when its causing repeat p+1 has been read. Hence nu in an n-transition tape is exactly the renewal count for horizon n-1.

Write f(z)=E z^J. The full finite law has generating function

    sum_(N>=0) sum_(k>=0) P(nu_(N+1)=k) u^k z^N
       = (1-f(z))/[(1-z)(1-u f(z))].

The mean increment mu=sum_(j=0)^(m-1) S_j, and (j+1)S_j=m(S_j-S_(j+1)) telescopes, with S_m=0. Therefore

    E J^2 = 2m-mu,   Var J=2m-mu-mu^2.

Renewal LLN and CLT give

    nu/n -> 1/mu,
    (nu-n/mu)/sqrt(n) -> Normal(0,(2m-mu-mu^2)/mu^3).

Thus the exact asymptotic unit-cost D-bank density is D/mu rather than the strict periodic-tape density D/(q-1); the typical random color tape is nowhere close to a repetitive full wheel. As q->infinity, mu~sqrt(pi(q-1)/2) by the product's Gaussian scaling and Riemann sums (dominate by exp(-j(j+1)/(2m))). The required density is therefore asymptotically D sqrt(2/(pi q)) when first taking long tapes for each q. No simultaneous growing-q/n claim is needed.

For four colors, J=1,2,3 with probabilities 1/3,4/9,2/9. Thus mu=17/9, density 9D/17, and variance coefficient for nu is 396/4913. This is an exact first-return observer in the same toy color model as the previous cut theorem. Forty length-200,000 random four-color tapes gave illustrative mean nu/n=0.529368 versus exact limit 0.529412.

## 2. Joint CLT and independence from the cut process (all fixed q)

Compare [the even/odd adaptive cut fluctuation theorem](https://github.com/eliottcassidy2000/math/commit/b527290403a37122a4e69786fd54df24dacb027a). The two observables are first-return hitting-bank cost and conflict-graph independent-set cost. They are not a priori independent because they use the SAME tape. Yet their leading fluctuations are independent.

Maintain a finite state containing the current color and the visited set since the last chosen hit. If next color y is already in that set, record one renewal and reset the set to {current,y}. Otherwise adjoin y. Start this chain after X_1. For q>=3 the reachable states are irreducible: every state can reset to a pair; via a fresh third color and a repeat one can change that pair, and by successive new colors any larger set containing the desired current color is accessible. A pair may reverse in one reset and return in two steps; there is also a five-step return using a third color (from pair {a,b} at a, take b,c,a,b,a), so the chain is aperiodic. This is a finite-state Markov additive process jointly recording renewal increments and the directed-cut indicators C_S(j)=1[X_(j-1) notin S,X_j in S] for all S. The bounded martingale Poisson-correction proof of the joint functional CLT applies (solve (I-P)h=g on centered state functions, with ergodic conditional covariances). The limiting fluctuation of the renewal count is the Brownian motion with the variance coefficient above.

Now exploit exact permutation symmetry, including for finite tape started uniformly. The renewal count is invariant under every alphabet permutation. All cut processes of a fixed cardinality a form one transitive orbit, and for ANY transition the sum of C_S over |S|=a is the fixed number binom(q-2,a-1). Thus their centered processes sum identically to zero. In the joint Gaussian process limit the cross-covariance of the renewal process with each cut process in a cardinality orbit must be the same, at any two times, and their sum is zero. It follows all cross-covariances are zero. The renewal Brownian motion is independent of the entire cut process limit.

For even q the normalized maximum independent-set fluctuation is a maximum of cut endpoints; for odd q it is the nested one-switch Brownian supremum from the earlier theorem. In both cases it is a function of the cut process alone, hence independent of the leading renewal-bank fluctuation. This is a genuine joint distribution statement, not just two marginal CLTs or an analogy about symmetry.

At q=4 missing cut labels give multinomial counts as before. Writing A_n for adaptive conflict-path independent-set count and nu for return interval hitting number, the limiting pair is independent:

    (nu-9n/17)/sqrt(n) -> Normal(0,396/4913);
    (A_n-n/3)/sqrt(n) -> (max_i G_i-mean_i G_i)/(2 sqrt(3))

with independent standard normal G_1,G_2,G_3 and independent first coordinate. The fixed bank itself is D(2+nu), so multiply its variance by D^2. Exact color circulations or actual prime adjacency must be checked separately; the statement merely gives a quantitative null and a way of falsifying it using two jointly measured observables.

## Archive roads

- [Alternating half-gap squared-energy budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/alternating-prime-wheel-sharp-gap-square-budget.md): minimum span and squared energy of a periodic wheel were distinct exact observables. Here periodic return density and random first-hit density are explicitly separated; no wheel optimum is treated as a prime distribution.
- [Affine prime endpoint half-turn clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-prime-endpoint-half-turn-root-reflection-quarter-clock.md): exact interlacing and endpoint root reflection depend on the actual first-hit register. Here the one already inspected next symbol makes the renewal increment begin at two distinct labels, not one.
- [Balanced palette to marked cycle embedding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-prime-palette-to-marked-cycle-embedding.md): a feasible palette alone does not fix a physical ordered word. The interval observer is sensitive to first returns whereas cut weight is an aggregate of directional transitions; their joint independence at CLT scale is derived only in the uniform stochastic model.
- Earlier [even/odd cut fluctuation](https://github.com/eliottcassidy2000/math/commit/b527290403a37122a4e69786fd54df24dacb027a) supplies the nonlinear max/switch functional. This proof yields independent asymptotic fluctuations even though both statistics are measured on one tape.

The next arithmetic task is to establish or test the required transition and physical first-return statistics in a genuine prime tape; the present result resolves neither Gilbreath nor Andrica. For a wheel-thinning tape its nonuniform transition matrix gives a finite-state renewal-reward alternative, not necessarily the closed iid birthday law.
