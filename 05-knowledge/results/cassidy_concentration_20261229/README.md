# High moments of the disk and what the 2968 angular labels recover

**Hardy's centered circle conjecture and the existence of a degree-57 Moore graph remain OPEN.** This note continues [Cassidy's constant and the two crossings](../cassidy_tournament_20261229/README.md). The disk result concerns the sum of powers on a specified grid. The Moore results are necessary conditions for completion and apply to any bijective placement of the ball labels.

## The new disk bound

For dyadic squared scale $X$ put $R=\sqrt X$ and let $\delta=1-\rho=0.00306086044998\ldots$ from the period-12 Jacobi series. Take $A(y)=\#\{(u,v)\in\mathbb Z^2:u^2+v^2\le y\}$ and
$$
 Z_h(y)=\frac{|2A(y)-A(y-h)-A(y+h)|}{X^{1/4}} .
$$
Take powers of two $h$ from $2^{\lfloor(\log_2 X)/4\rfloor}$ through $H=2^{\lfloor\log_2(\delta R)\rfloor}$, and multiples $y$ of $h$ in $[X-8H,2X+8H]$. This is the same grid as the [earlier one-sided test](../cassidy_tournament_20261229/ENERGY.md).

**PROVED, with cited inputs.** We obtain
$$
 \sum_{h,y} Z_h(y)^6\ll_\epsilon X^{1/2+\epsilon},\qquad
 \sum_{h,y} Z_h(y)^{2\pi}\ll X^{1/2+\delta}.
$$
The latter holds with $\delta$ replaced by any exponent strictly above
$$
   \delta_*=\frac{5}{276}\left(2\pi-\frac{214}{35}\right)
          =0.00305977523358\ldots .
$$
The difference $\delta-\delta_*$ exceeds $10^{-6}$. These estimates hold for the specified filtered circle and divisor counts too. The proof does not improve the known pointwise exponent by taking the largest summand. Its purpose is to constrain how many large imbalances can occur together.

| Step | Mechanism and boundary |
|---|---|
| [Sixth moment](MOMENTS.md) | For an imbalance of normalized height $V$, truncate at about $R/V^2$. The Gram bound and the derivative test for very close samples give $O_\epsilon(X^{1/2+\epsilon}V^{-6})$ large comparisons. A band with arbitrary phases can saturate this estimate. |
| [Beyond six](TURN.md) | Completing a quadratic phase leaves reciprocal sums. [Heath-Brown's exponent pairs](https://arxiv.org/pdf/1601.04493#page=4) at 8 and 9 cross at $V=R^{5/138}$. [Huxley's bound](https://doi.org/10.1112/S0024611503014485) controls the residual diagonal term. The permitted orders reach just beyond $2\pi$. |
| [All fixed orders at the two ends](MIXED.md) | Pair the true smooth frequency block with a filtered physical count. For any fixed $0<\delta_0<\delta$ the only remaining band sizes are $R^{4\delta_0/(q-1)}<M<R^{1-2\delta_0/(q-1)}$. The full bound on these bands at unbounded $q$ is equivalent to Hardy. |

The order $2\pi$ is a real absolute moment. The first large integer order from the [angular denominators](../cassidy_tournament_20261229/ANGLE.md#the-boundary-at-2000) is $2\cdot80=160$. The argument above does **not** establish that grid estimate.

[The return version](RETURN.md) uses the concurrent adaptive angular samples. Only the quadratic weight needs the spectrum, recoverable from a larger block. All higher powers can be put on averages of the physical readings. The missing estimate is (1) there.

## What happens at 160

[The local limit](FOURIER.md) treats every fixed order $2q$ with $q\ge73$. It measures gaps between two sums of $q$ square roots weighted by actual sum-of-two-squares counts. The leading near-resonance term cancels in a smooth physical window. The absolute error from this calculation still grows too rapidly with $q$.

[The integer comparison](INTEGER.md) shows why sharper arithmetic matters. One can modify the dual coefficients in infinitely many disjoint bands, retaining the represented integers, all residues modulo eight, the stated local gap estimate, a small prefix error and the lower moments. A **single positive comparison** then contributes at least a constant times $X^{40/41}$ to the 160th moment on infinitely many grids. The modified Fourier observable and the direct count from those new coefficients disagree. The physical disk uses the same $r_2$ on both sides. An argument treating these as independent data would miss this restriction.

## All 53 branches

**PROVED conditional on completion.** Given one root and four omitted branches, let $L$ be the graph on the other $53\cdot56=2968$ leaves. Label those leaves by any bijection with the nonzero lattice points of squared norm **at most** 80. Only 24 lie at exactly 80. With $n_y$ their squared norms, measure
$$
 B(x)=\sum_{y\sim_L x}\cos\!\left(\frac{2\pi r n_y}{80C}\right),
 \qquad r=\frac{49846957}{50000000}.
$$

* [Recovery](RECOVERY.md) shows that the bare adjacency and one exact real reading per vertex determine all 2968 squared norms. A signed difference in the kernel of $L$ would require at least 159 positive and 159 negative sites, while the largest shell has only 120 sites.
* Every branch has at least three distinct readings. At least 52 of the branches have at least four. At least 11 shells with a total of at least 696 points split into more than one reading. If the two shells of squared norms 50 and 75 are both unsplit, this strengthens to 30 shells and 2010 points. Divisibility in the last assertion uses both reverse counts.
* [Symmetry test](MOORE.md) shows that even the last decimal digit of each squared norm excludes nonidentity color-preserving automorphisms. Every nonidentity automorphism changes at least 102 of the angular readings. [The uncolored exterior group](GROUP.md) has order in $\{1,3,5,7,21\}$. These are upper restrictions, not constructions.

The cosine encoding works because the calibrated $2r$ has reduced denominator larger than 52. This is a concrete use of the angle convention and an indication of its scope. It does not require an extremum of the analytic moment problem to correspond to a vertex of the graph. A labeling carries no alignment between the Euclidean rotations and the graph matchings.

## Research handoff

The inherited mechanism was the [one-sided comparison plus its second moment](../cassidy_tournament_20261229/ENERGY.md). The hostile examples were the [staircase](../cassidy_tournament_20261229/BLOCKS_SHARP.md) and [unsigned near pairs](../gauss_circle_odd_star_20261207/RESONANCE.md). The correction to a single fixed exponent is to keep moment order unbounded. The side information retained here is physical phase and, on the graph side, the four erased line classes. This uses the [separation of scale from regularity and retention of phase](../../../00-navigation/META-PATTERNS.md). The most useful remaining analytic test is equation (1) of [the mixed estimate](MIXED.md) on its stated middle range.

The arguments are written proofs, with no formal verification or claim of priority. From this directory the finite checks are

```sh
set -eo pipefail
for test in turn_exponent moore recovery
do
    python3 -B "$test.py" | diff -u "$test.out" -
done
```

These compare rational exponent bounds, all lattice shell sizes, digit classes, 171 three-group profiles and the split-shell arithmetic. They do not enumerate putative Moore graphs or establish the asymptotic statements by finite sampling.
