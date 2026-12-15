# Short joint witnesses from fundamental circuits after fixing the output

This bounds the archimedean rounding cost left open in [Hadamard’s exact height slope](https://github.com/eliottcassidy2000/math/blob/517954b340d115cce806a0ff2b8db38e530cb4a8/research/project11-projected-kernel-sharp-witness-height.md). It applies to any supplied common integer chart. It does not infer a short chart from local rank, nor does it claim the actual Witt menus have small minors.

## An affine rounding bound from a single column chart

Let B be any integer matrix, of rank r over Q, with n columns. Let d=n−r. Suppose the affine system Bx=b has an integer solution x₀. Fix r linearly independent rows and r pivot columns I forming a nonzero minor. For each free index f, the unique rational kernel direction supported on I∪{f} with f-coordinate 1 comes from Cramer’s rule. Clear denominators and divide content to get a primitive integer circuit v_f with positive f-coordinate. These form a real basis of the kernel, though a *single* chart’s circuits need not generate the integer kernel. Put

    U = max_{f not in I} |(v_f)_f|,
    S = max_{i in I} Σ_{f not in I} (v_f)_i²,
    W = max_{i in I} Σ_{f not in I} |(v_f)_i|.

Use zero for maxima over empty sets. If r,d>0, every real solution y of By=b has an integer solution x of the same equation with

    ||x−y||∞ ≤ min( max(U,W)/2, max(U, √(S log(4r)/2)) ).

For r=0 the bound is 1/2 when n>0, and for d=0 it is zero. The first bound is exactly centered rounding on the chosen circuits. To get the second bound, write y−x₀=Σ t_f v_f. Independently round each t_f to either adjacent integer with mean t_f. At each free coordinate at most one circuit contributes, giving error ≤U. At pivot i the error is a sum of independent centered variables in intervals of lengths |(v_f)_i|. Its two-sided tail at u is ≤2 exp(−2u²/Σ(v_f)_i²): for a variable supported on an interval of length v, the second derivative of its log moment generating function is a tilted variance at most v²/4. Integrating twice and applying the exponential Markov inequality gives the bound. Take u=√(S log(4r)/2) and union bound over the *pivot* coordinates only. When S=0 the pivot error is identically zero. Some rounding choices therefore work. Crucially x₀ plus an integer combination of the circuits still satisfies every named equation and keeps every entry of b exact.

Let Δ be the maximum absolute r-minor of the fixed r-row basis divided by the gcd of its r-minors. This equals the largest coordinate of the primitive wedge of the rational row space, so it is independent of the chosen basis rows. Every Cramer circuit entry has absolute value ≤Δ, as its intermediate determinant coordinates are all divisible by that gcd. Thus the additive cost is at most Δ times the smaller of d/2 and max(1,√(d log(4r)/2)) for d>0. The rowwise bound above can be far smaller than the uniform Δ bound. This is a single-chart quantity; there is no product of CRT check moduli.

## The square-root scale is real, even with unit entries in the chart

Take d=4^a and a Walsh matrix H of order d, with HᵗH=dI, and B=[I | H]. Use the identity columns as pivots, b=0, and y=(−H·(1/2,…,1/2), (1/2,…,1/2)). For every integral exact solution the free-coordinate difference z has entries of absolute value at least 1/2. Hence ||Hz||∞ ≥ ||Hz||₂/√d = ||z||₂ ≥ √d/2. All chart circuits have entries 0,±1, but rounding can still cost √d/2. Equality at this y is attained: for d=4, one Walsh sign vector (1,1,1,−1) maps to (2,2,2,−2) in tensor order; tensor it a times and take z to be half that sign vector. The same local XOR character table which has only unit entries is responsible for the large transverse cost in the simultaneous geometry. This lower bound concerns the coefficient size in the chosen chart, not the largest minor over all charts.

## The Project 11 distinction

To round a prescribed output vector v, append its observation matrix C to the original membership equation matrix A and use B=[A;C], b=(0,v). Availability of an integer x₀ is exactly the output feasibility issue covered by the [relative row-lattice residue test](https://github.com/eliottcassidy2000/math/blob/5a762c556c5fe3a21677764e7dbe4c73f31f02e2/research/project11-marked-equalizer-evaluation-loss-spectrum.md) when the actual integral kernel image is retained. The rounding bound applies to the best real witness for v. If different membership slots have different height caps, rescale the measured coordinate errors by their caps in the same proof. A real witness inside the cap by at least the computed error has an integral witness inside it. If support is fixed by the source cut, omit disallowed coordinates from the presentation in the first place; no rounding step may reinsert them.

[Shannon’s pinned lowering trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e064a8e9853cf3de4500f87f14de40c099ea04a/sources/project11-normalized-output-evaluation-and-stage-weight-gluing.md) reads only the normalized evaluation, while the membership witnesses still certify bounded inclusion. The right matrix therefore appends only the required observation or fresh output, but its domain keeps the separate witness slots and its rounding obligation is on those original slots. A height estimate on the observation alone is insufficient. The route that remains: find a sparse pivot with controlled square row sums on the actual bounded stage, not only a commutative diagram for normalized evaluations.

## Three unrelated archive draws

- [Lonely-runner discrepancy as cycle resistance](https://github.com/eliottcassidy2000/math/blob/6be868e3e6c84522ae8af346d034fd2fe0e6ccbb/07-reflections/the-lrc-discrepancy-is-a-cycle-resistance.md) separates a signed shadow from a quadratic cost. The rounding proof prices the *squared* pivot-row coefficients, not their signed sum.
- [Cuboid Dehn session’s face-polynomial count](https://github.com/eliottcassidy2000/math/blob/6be868e3e6c84522ae8af346d034fd2fe0e6ccbb/05-knowledge/results/cuboid_dehn_s112.out) counts low/high/spanning states at each coordinate. Here the two corner choices are coupled through the same pivot equations, not through a coarser face classification.
- [The archived sharp 9/4 growth-lemma test](https://github.com/eliottcassidy2000/math/blob/6be868e3e6c84522ae8af346d034fd2fe0e6ccbb/01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md) tests which exponent is forced by the method with an explicit extremizer. The tensor Walsh example plays precisely that diagnostic role for the square-root rounding scale.
