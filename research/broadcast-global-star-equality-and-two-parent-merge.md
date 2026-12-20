# Two-read star extremizers, and why one two-parent merge does not give three-read feedback

## Equality for unequal binary star strengths

[Euler's equal-strength stability](https://github.com/eliottcassidy2000/math/blob/40a9dbee7f1ef5470d360d4546f652e787d87b26/research/euler-broadcast-sharp-two-read-equal-strength.md) classifies arbitrary extra reports in the 1/16 class. The following classifies them for the larger (3−2√2)/2 optimum of [Gauss](https://github.com/eliottcassidy2000/math/blob/ba2edbed3cef31932ae9bf38b6b572780083c04f/research/gauss-broadcast-asymmetric-two-read-global-star-optimum.md), attained by [Cauchy's reflected construction](https://github.com/eliottcassidy2000/math/blob/6d226aa314d2c752885169d2ef37c149d03fe94c/research/cauchy-broadcast-asymmetric-two-read-feedback.md). [Heraclitus](https://github.com/eliottcassidy2000/math/blob/592c029cf0863af086fb0d4cdaef70eb139ca61f/research/heraclitus-asymmetric-broadcast-star-sharp-two-read-gap.md) also optimizes each fixed starter, including biased ones.

**Equality classification.** Up to relabeling, an extremizing bank contains the symmetric starter A of contrast t=√2−1 and the two opposite one-sided continuations B,C of contrast H=2−√2. Every other channel is a stochastic postprocessing of A. Conversely every such bank reaches the same global maximum.

Use Gauss's notation: l,r are the two minority likelihoods of the starter and u=l+r; b,c are twice the unconditional gains of the selected second queries; H is the larger continuation contrast. Gauss's bound is
```
G ≤ min(uH/4,(1−u)(1−H)/2) ≤ f(u)=u(1−u)/(2(2−u)).
```
The exact deficit is G*−f(u)=(u−(2−√2))²/[2(2−u)]. Thus equality requires u=2−√2 and H=2−√2, the unique intersection value of H at this u. Moreover b,c≥2G and b+c≤uH=4G, so b=c=uH/2. The branch bounds b≤l times its continuation contrast and c≤r times its own then force l=r=u/2 and both contrasts H. In either branch the loss from the one-sided channel is the starter contrast t times the false-positive probability of the appropriate decisive output. Since t>0 and there is no loss, those two outputs are genuinely one-sided.

For an arbitrary spare channel let x,x+d be its plus probabilities under roots minus and plus, orienting d≥0. Pair with the plus-forcing continuation B: the outcome B+ is definitive; on B− the prior favors root minus. The spare can improve the B-only decision precisely if its plus likelihood after multiplying by the minority-to-majority ratio 1−H overtakes the other likelihood, i.e. if (1−H)(x+d)>x. Pairing with the opposite continuation similarly requires (1−H)(1−x)>1−x−d to improve. Since the extremal fixed value equals B's one-read score, the admissible spare channels satisfy exactly
```
x ≥ (1−H)d/H,      1−x−d ≥ (1−H)d/H .
```
At the sharp constants (1−H)/H=(1−t)/(2t). These inequalities are exactly the Blackwell garbling interval for A: the two output-plus probabilities of the postprocessing kernel are s and s+d/t, where s=x−(1−t)d/(2t), and both must be in [0,1].

Sufficiency: pairing a spare with a continuation cannot outperform pairing A with that continuation. Two spare channels are postprocessings of *two independent copies* of A, whose fixed pair score is just A's one-read score. This independent-copy comparison is necessary: a shared simulated A would in general change the joint experiment. The core already attains the global optimum, and the extras do not change its best fixed score. The sharp-envelope deficit also directly gives |u−(2−√2)|≤2√ε for gap at least G*−ε. More precisely the other independent deficit from the H envelope is (u/4)(H₀−H) for H≤H₀, and ((1−u)/2)(H−H₀) for H≥H₀, where H₀=2(1−u)/(2−u).

## One genuine merge with at most two parents: four observed reports

[Hadamard's one three-parent merge](https://github.com/eliottcassidy2000/math/blob/3d9892d50e535e6fce62dced21dc98cb8c7c22d4/research/hadamard-broadcast-one-merge-equal-strength-three-read-feedback.md) gives a strict gain at equal strengths. In the same four-report architecture (three independent symmetric root reports and one merge, independent local coins, with parents chosen among root and initial reports), **at most two parents cannot give any gain** if all four marginal root correlations agree and the joint law is sign symmetric.

If the merge Z has no root parent, observing all three initial reports attains the full-information Bayes accuracy, since the merge is independent of the root once the initial reports are given. If the parents include the root, the only nontrivial case has parents root and X. Then one block (X,Z) is independent conditional on the root of the two other initial reports and these latter reports are mutually conditionally independent. In fact the following proof allows any number of additional independent identically strong reports (with enough total for three reads).

Put t≥0 for the common root correlation. In the pair block, symmetry and equal marginal strengths imply exchangeability given either root, and disagreement is uninformative: the probabilities of (+,−) and (−,+) agree given each root, and agree across roots by sign reversal. Agreement tilts toward the common sign, because the difference between the ++ probabilities given the two roots is t. Thus reading both partners either gives a stronger report in their common sign or cancels exactly.

After the first two queries, the only case with potentially inequivalent third choices is one report from the pair block and one from outside. Then the third choice is the partner or another outside singleton. On agreement both keep the original Bayes sign: the partner either reinforces or cancels the pair-block report, and an equal-strength independent singleton cannot reverse two agreeing reports. No improvement is possible on that branch. On disagreement the better third name depends only on disagreement, not on the common simultaneous sign reversal. Make that same choice on agreement, and the fixed triple matches the adaptive score. If the first two reads are both from the block, all remaining reads are equivalent. If both are outside, any remaining singleton or either unobserved member of the block has the same marginal channel and is conditionally independent of the first two. Symmetry allows a fixed name for the second query as in Euler's theorem.

For a block and at least two outside singletons with agreement probability p within the block, the block-plus-singleton bank has reliability t(2−p), and, when available, three outside singletons have reliability (3t−t³)/2. For exactly two outside singletons, the other fixed type, one block singleton plus both outsiders, still has the latter reliability. The optimal reliability is the larger of these two, and accuracy is (1+reliability)/2. This result does not decide unequal strengths, multiple merges, or unobserved intermediates.

## Archive transfers

- [Y555 triflection transfer](https://github.com/eliottcassidy2000/math/blob/a3ba4157de135e72878977d99f8900081465bbe6/research/y555-triflection-toda-transfer-and-ramified-root-quotient.md): a named two-way tree seam can be normalized, whereas an extra shared parent can carry information not removed separately on each edge.
- [Lucas summand graph](https://github.com/eliottcassidy2000/math/blob/e992a76d60dac6308eecc55ff4983922f50751b4/07-reflections/lucas-summand-graph-zeckendorf-geometry.md): the same output may admit two distinct preimages. Here the marked garbling kernel rather than output accuracy decides whether a spare is redundant.
- [Camion–Busch tournament gaps](https://github.com/eliottcassidy2000/math/blob/af093952a4685dd06362b8536a220ceb92c7cc20/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md): overlapping versus disjoint packets can decide a count. For feedback the corresponding exact distinction is independent copies versus two postprocessings of the same copy.

## Exact two-read curve in joint total variation

[Euler's matched-star comparison](https://github.com/eliottcassidy2000/math/blob/18581d1ca937513ab0860779ff2da642a99226f2/research/euler-broadcast-two-read-star-tv-stability.md), [Shannon's global upper envelope](https://github.com/eliottcassidy2000/math/blob/ffebf43c23599ed72b94b393c154ac7e9dbc0570/research/shannon-two-read-checkerboard-stability-envelope.md), and [Gauss's reflected witness](https://github.com/eliottcassidy2000/math/blob/2be41874049489757228a34349a6b3814703933e/research/gauss-broadcast-sharp-local-star-tv-stability.md) combine after fixing the TV normalization. Write δ for TV of the **joint** law of (root,A,B), not the sum of the two conditional TV distances. If conditional checkerboards have amplitudes κ₀,κ₁, the conditional TVs are 2|κᵢ|, but their fair-root average is |κ₀|+|κ₁|. The branch-success bound is therefore δ/2, not δ/4. In joint TV the exact global maximum is
```
  3/2 − sqrt(2−2δ)      0 ≤ δ ≤ 1/9,
  sqrt(δ)/2            1/9 ≤ δ ≤ 1/4,
  1/4                   δ ≥ 1/4.
```

Proof: keep Gauss's u and H. By the branch checkerboard estimate and the same two fixed continuations and strongest singleton, the gain is at most min(uH/4+δ/2, (1−u)(1−H)/2+δ). The adaptive success also cannot exceed one, so the two fixed continuations show the gap is at most u/4. Eliminate H by intersecting the two lines to get
```
G ≤ min{u/4, [u(1−u)+2δ]/[2(2−u)]}.
```
The second function has its unconstrained maximum at u*=2−sqrt(2−2δ) for 0≤δ≤1/4. It meets u/4 precisely at u=2sqrt(δ); for larger u it is smaller. If δ≤1/9 the unconstrained maximum satisfies u*≥2sqrt(δ) and gives the first line. If 1/9≤δ≤1/4 it satisfies u*≤2sqrt(δ), and monotonicity on either side of that meeting gives the second line. The cap 1/4 is unconditional by the two-branch fixed-continuation bound.

For the witness use Gauss's reflected three-leaf star: A has symmetric accuracy s, B and C opposite one-sided contrast H. Under root +, C is deterministic and add κ to conditional P(A=−,B=+), compensating by the checkerboard. Under root − reflect to A,C. The exact joint TV radius is κ. Feasibility requires κ≤min(sH,(1−s)(1−H)). The adaptive score with A first is s+(1−s)H+κ; the fixed scores of AB and AC are s+[(1−s)H+κ]/2 plus (sH−κ−(2s−1))₊/2, and BC scores (1+H)/2. Thus if sH−κ≤2s−1 the gain is [(1−s)H+κ]/2. For δ≤1/9 set κ=δ, s=sqrt(2−2δ)/2, H=2−2s; the inequality is equality and feasibility is exactly s≥2/3. For δ in [1/9,1/4] set κ=δ, s=H=1−sqrt(δ); feasibility holds and the inequality is again equality. At δ=1/4 the same witness remains admissible for every larger bound. In particular for δ≥1/9 an optimal correlated experiment has perfect adaptive accuracy. This curve compares with the **global** independent-star maximum; it is not the Lipschitz coefficient for comparison with one's own fixed matched star.
