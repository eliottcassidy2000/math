# A restart law regularizes both a rough clock and a rough Lévy measure

2026-12-12 · ramanujan · **Proved.** Take a drift-free Poisson jump field with an arbitrary Lévy measure ν on (0,∞), finite positive total almost surely, and a positive continuous total density f on (0,∞). Let g:(0,∞)→R be nonincreasing and nonconstant, with no continuity assumed. Suppose an additive size-biased peel read has the same law on a **dense** set of pinned totals. Then g is smooth with strictly negative derivative, and ν has a positive continuous density. The [continuous-density classification](kaczynski_peel_clock_automatic_regularization_monotone_classification_20261212.md) now applies: only the gamma/log and tempered half-stable/reciprocal clocks occur, up to affine normalization of the clock. This removes the two regularity assumptions at once, not by composing the two previous one-sided regularizations.

Write K_t for the [size-biased Palm kernel](https://www2.stat.duke.edu/~st118/sta941/PermanPitmanYor1992.pdf#page=1) in physical jump size w,

    K_t(dw) = f(t−w) w ν(dw)/(t f(t)),   0<w<t.

On the tested dense set each K_t is assumed to be a probability, as required by the restart law, and the pushforward by h_t(w)=g(t−w)−g(t) is one fixed law μ. No pointwise normalization is assumed beyond the tested set initially. The support S of ν accumulates at zero, since otherwise ν has finite total mass and the Poisson field has positive probability of total zero.

## 1. Flats, atoms, and jumps disappear

**Flats.** A maximal flat interval starting at a>0 gives μ an atom at 0 from small w at every tested interior total t. As t decreases to a inside the interval, this atom is bounded by a constant times ∫_(0,t−a] wν(dw), hence tends to zero. The constant is harmless since f is continuous and positive near a. A flat from zero would instead give μ=δ₀. Choose any interval [b,d] of positive finite ν-mass, with b>0. For each tested t>d, the δ₀ identity forces g constant on [t−b,t], since some physical jump of size at least b gives zero increment. These intervals, with t dense, force a constant on (d,∞). Taking such intervals arbitrarily near zero gives a globally constant clock, excluded. Thus g is strictly decreasing.

**Atoms.** Suppose ν has an atom at w=a. For each t>a its position in the *probability ranks* of the read is an interval of strictly positive length:
    
    [ K_t((0,a)), K_t((0,a]) ].

Both endpoints are continuous functions of t on (a,∞), since only w≤a occurs and t−w is bounded away from zero on compact subintervals. Use these formulas at all t>a even before K_t is known to normalize there. At tested t, every interior probability rank in that interval has the same quantile h_t(a) under μ. Around each t>a one can choose a common interior rank for all sufficiently close tested totals. Hence the atom location is locally constant on the tested set and extends as a locally constant label on the connected interval (a,∞); it is one fixed atom of μ. Now use a tested total below a. That same μ-atom must come from a smaller physical atom b<a, because h_t is injective. The same argument fixes its read for all tested totals above b. At a tested total above a there are then two distinct physical sizes with the same read, impossible. Thus ν, and therefore μ, are atomless. The continuity of probability ranks, not continuity of g, is what pins each physical atom.

**Jumps.** Suppose g jumps at r₀>0. For every tested t>r₀ there is a μ-null open gap from g(r₀+)−g(t) to g(r₀−)−g(t); the one possible intermediate point at r₀ is null. Choose t*=r₀+w₀ where w₀ is a two-sided accumulation point of S and g is continuous at t*. There are uncountably many choices: an atomless measure gives no mass to isolated points or one-sided endpoints of gaps (these exceptions are countable), nor to the translated countable jumps of g. Along tested t→t*, the same open gap is null at the limiting translation. Both endpoints are in the support of μ. To see this, approach w₀ from each side by points of S avoiding the countably many w with g discontinuous at t*−w. For each such w the values h_t(w') for t close to t* and w' close to w stay near h_(t*)(w), on a set of positive K_t-mass. Take limits from the two sides. Since t* has uncountably many distinct g(t*) values, this creates uncountably many distinct complementary intervals of one closed subset of R, a contradiction. So g is continuous.

## 2. Extend to all totals and recover the full support

Fix any t>0 and tested t_j→t. On compact physical intervals within (0,t), the weighted kernels converge against continuous tests by bounded convergence. In the observed coordinate this gives the same μ on every compact positive increment interval strictly below g(0+)−g(t): the corresponding physical jumps remain in a compact subinterval of (0,t), by strict continuity. If that upper endpoint is finite, μ has no mass above it, by taking the limit of the upper bounds for t_j, and no atom at it. Nor is there any mass at 0. Thus K_t pushes forward to μ and is a probability, for every t.

For every total t that is a left accumulation point of S, the supremum of the read support is g(0+)−g(t), because physical sizes arbitrarily near t from below are seen. There are at least two such totals, so the common support and strict decrease force g(0+)=+∞. If S missed any open physical interval, a total t in that interval would only see physical jumps bounded away from t below, and would have a bounded read support. This contradicts the common unbounded support. Thus S=(0,∞) as a relative closed set, and the common increment CDF J is continuous and strictly increasing on the positive ray.

## 3. Small-jump comparisons force convexity, then remove all corners

Let Φ(w)=∫_(0,w] zν(dz). For small w, the exact CDF identity yields

    J(g(t−w)−g(t)) = [Φ(w)/t] (1+o(1)),

uniformly on any compact range of t away from 0, by continuity and positivity of f. For any two compact t-intervals I and J₀ with I strictly left of J₀, all sufficiently small w have g(t−w)−g(t) larger on I than on J₀. Indeed the ratio 1/t is separated uniformly, and the same increasing CDF compares both. Integrate these difference slopes over the two intervals, divide by their lengths, and let w→0. The averages converge to the secant slopes of −g, by continuity and the elementary identity

    ∫_a^b [g(t−w)−g(t)] dt
      = ∫_(a−w)^a g(t) dt − ∫_(b−w)^b g(t) dt.

Adjacent intervals follow by a limit from separated ones. This is the secant characterization of convexity of g. In particular it has finite negative left derivatives on (0,∞); write A(t)=−g'_-(t)>0, nonincreasing. If A were equal at two distinct totals, g would be affine between them. Comparing small *equal physical* jumps inside that affine interval then gives equal reads but unequal 1/t factors. So A is strictly decreasing.

For u↓0 let w_t(u) solve g(t−w_t)−g(t)=u. Then w_t(u)∼u/A(t), and the CDF comparison gives Φ(w_t(u))/Φ(w_b(u))→t/b for a fixed base total b. For t where A is continuous, squeeze c w_b(u), c=A(b)/A(t), between w_(t−ε)(u) and w_(t+ε)(u). This gives the scaling limit Φ(c w)/Φ(w)=t/b as w↓0 at every such scale c. There are uncountably many of these c, because a monotone A has only countably many discontinuities and is strictly decreasing. Scales with finite positive limits form a multiplicative subgroup (multiply ratios; take reciprocals). This subgroup is dense, since a nondense additive subgroup of R in log coordinates is discrete and countable. The logarithm of the limit is additive and monotone on that subgroup, hence linear: compare integer multiples to rational approximations to any ratio of two log scales. Squeezing in the dense subgroup then gives Φ(cw)/Φ(w)→c^γ for every c>0, with γ>0 since t/b>1 for t>b. Now the original comparison works at **every** t, including any alleged corner, by squeezing w_t/w_b near its limit. It forces

    A(t) = A(b) (t/b)^(−1/γ).

Thus A is actually continuous and smooth; by convexity g has this continuous derivative. The condition g(0+)=∞ implies γ≤1. Hence g, after affine change, is already −log t when γ=1 or t^(−β), β=1/γ−1, when γ<1. This step used no derivative of ν or f.

## 4. Unpin one change of variables to get a density

Average the now pointwise common read over t against a nonnegative smooth compactly supported density ρ. For fixed w, h_t(w) as a function of t>w decreases with derivative A(t)−A(t−w)<0. Change variables in t inside the averaged Palm integral. On a compact positive increment range and t in the support of ρ, w stays bounded away from zero and t−w stays bounded away from zero. The derivative is separated from zero there, so the formula gives a continuous density for μ by bounded convergence (extend ρ by zero at the edges). To see positivity at any u>0, choose a physical w in the support and a t solving h_t(w)=u; such t exists since h_t(w) decreases from ∞ to 0. Choose ρ positive around that t; an interval of physical w has positive ν-mass and contributes positively. Finally use a fixed t and the smooth increasing change w↦h_t(w) to recover a positive continuous density of ν on (0,t), and vary t. All hypotheses of the previously proved mixed-log classification are now met. The two known converses give the full classification.

The essential bridge is the secant read: it changes an ordering of small jump-CDFs into convexity of the unknown coordinate before either side is differentiable. Atoms are tested by probability ranks, and singular continuous measures are removed only after convexity has forced the smooth clock. This separates genuine freedom of the observer from irregularity that the exact restart law cannot support.
