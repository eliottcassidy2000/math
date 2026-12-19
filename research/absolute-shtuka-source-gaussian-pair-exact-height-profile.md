# The Lean Gaussian pair axiom gives the exact height profile

The [fixed-support continuity result](./absolute-shtuka-source-height-continuity-at-differentiable-shifts.md) identifies differentiability as a sufficient condition for optimizer convergence. The actual source has a sector where the full answer can be computed, including nondifferentiable limits. See [M64137, lines 183–196](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M64137.lean#L183-L196) for the Gaussian pair clause, [M17294, lines 22–31](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M17294.lean#L22-L31) for integrated join rank, and [M21999, lines 70–90](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M21999.lean#L70-L90) for the proof that the pair is the expectation of a marked maximum.

In the one-row two-column scheme of all ones, let the shifts be β₁,β₂ and let d be the distance `w368385` of the admissible comparable pair. Under the source pair hypotheses, shift equivariance and `w887255.pair` give
```
J(β₁,β₂) = β₂ + E[(d Z − (β₂−β₁))_+],       Z ~ N(0,1).
```
Put t=β₂−β₁ and let Φ be the standard normal cdf (not the source's Frobenius). For d>0 this is everywhere smooth in the shifts; differentiating the positive-part integral gives the exact mass vector
```
sh = (Φ(−t/d), Φ(t/d)).
```
In this board w is forced to equal sh. Both entry logs vanish. Therefore the refined real height budget in the source star clause is exactly the binary entropy
```
B(d,t) = h₂(Φ(t/d)).
```
Here “exact budget” means the maximum feasible right-hand side, not an assertion that the prime defect attains it. The original [uniform bound in M78255.w613016](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M78255.lean#L109-L114) is log 2; it is strict for every nonzero marked standardized shift. For small t/d the loss is (t/d)²/π+O((t/d)^4), by the Taylor series of Φ and binary entropy.

At d=0, the source formula is max(β₁,β₂). For t≠0 the support is a single column and the budget is zero; at t=0 the feasible subgradient interval is the entire probability simplex and the optimal budget is log 2. In an approach d→0,t→0, the limiting budget is h₂(Φ(a)) if t/d→a, taking value 0 for |a|=∞. Every value between 0 and log 2 occurs on a path, and the orientation-dependent quota bit depends on the *sign* of a although the scalar budget does not. In particular, retaining only d,t after they have both become zero loses the marked ratio. Conversely retaining that ratio and the one-row matrix recovers both the limiting quotas and the budget exactly. This is a source-conditional regime calculation for admissible Gaussian pairs, not an assertion that any particular global arithmetic family reaches every path.
