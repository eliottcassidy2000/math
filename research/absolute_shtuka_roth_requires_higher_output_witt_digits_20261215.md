# The released Roth gate needs output-side Witt digits, not just extra input digits

**Scope.** This strengthens the [balanced](https://github.com/eliottcassidy2000/math/blob/eff1c510359ef32000797837e6349935371ee79d/research/roth-head-sector-vanishes-on-balanced-source-weights.md) and [actual-margin](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5db06fef34ba805ae8f9e0d86962d2f5f70446d5/research/roth-head-sector-nonvanishing-obstruction-actual-margins.md) head tests. Those tests restrict the whole recursion to an ordinary powered-head presentation. Here the membership proof may use **all** auxiliary slots and relation polynomials in the released recursion. The restriction is on which coordinates appear in the output of a stage. The result is a source-traced mathematical bound, not a Lean rebuild.

## Graph substitution of the actual relation

The original [graph input](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M05058.lean#L24-L31) is Z−F(X,Y), for a homogeneous binary integer form F of degree d. Let X,Y,Z denote generic length-n p-typical Witt vectors. Substitute the actual Witt graph Z=F(X,Y), retaining all n input digits of X and Y. Call this algebra homomorphism σ. Assume the end coefficients of F survive at p, so F mod p is coprime to both head axes.

The [weight on digit j](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M36453.lean#L26-L45) is p^(j+1−n) times its slot weight. Set N=p^(n−1). The [factor map](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M58801.lean#L12-L22) sends the two ordinary variables to X_0^N,Y_0^N. The [relation space in M56484](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L88) substitutes the Witt relation into polynomials cut off below weight one. Such polynomials have zero constant term, so the **entire** relation space maps to zero under σ, including the higher-coordinate part. No intersection of source spaces is assumed to commute with this substitution: only the forward ideal inclusions are used.

Write W_1,W_2 for the two stages and g=3h. Taking σ of their defining memberships gives
```
σ(W_1) ⊂ (Y_0^(KN));
σ(W_2) ⊂ (Y_0^(gN), Y_0^(KN)) ∩ (X_0^(gN), Y_0^(KN)).
```
Indeed all old-stage contributions are divisible by Y_0^(KN), even after multiplying by an arbitrary auxiliary, and both branch conditions are necessary. This remains true if W_1 is nonzero and uses every output digit.

## A syntactic restriction with arbitrary auxiliary witnesses

Suppose a stage output P uses arbitrary X_j,Y_j but no Z_j for j≥1, and its weight cap is γ. Group P by the monomials of X_1,Y_1,...,X_(n−1),Y_(n−1). On each coefficient the substitution is the *ordinary* graph Z_0=F(X_0,Y_0). The tails are independent variables in the target polynomial ring. Therefore a required head monomial divisor on σ(P), or membership in a head monomial ideal, applies to each coefficient separately. Its residual budget is at most γ, as all digit weights are nonnegative.

The actual X and Y slot weights are at least λ. Relax both head weights to λ/N, and relax the Z_0 weight downward to min(τ_Z,dλ)/N. For an ordinary homogeneous coefficient Q of degree D in the graph, its least relaxed presentation weight is
```
(λ D − (dλ−min(τ_Z,dλ)) ord_F(Q)) / N.
```
To see this, the allowed presentations at degree D are sums of F^j times degree D−dj forms. Under a cap, permitted powers j form an upper interval, whose sum remains divisible by its smallest power; conversely that power can be replaced by Z_0^j. Because F is coprime to the axes, **every** nonzero Q divisible by X_0^uY_0^v costs at least (u+v)λ/N. This proof also works at zero Z weight.

The [actual source margins](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10391.lean#L36-L70), with s=1/(K+e) in [M07083](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M07083.lean#L114-L182), give γ_0<Kλ and γ_1≤5hλ<2gλ. Consequently:

- **Stage one.** Every admissible output that is nonzero on the full Witt graph contains a genuine higher Z digit. Keeping arbitrarily many higher X,Y digits in the output cannot help, regardless of the auxiliaries used to prove membership.
- **Stage two if the first stage is graph-null.** If the first stage is restricted to outputs without higher Z digits, it contributes zero on the graph. The second stage then requires both marked axis factors, costs at least 2gλ in the same output sector, and is also graph-null there.
- **Stage two with the first stage unrestricted.** Keep the displayed monomial ideal as a necessary test, not the stronger first-stage-graph-null bound. If the Z weight is undiscounted (τ_Z≥dλ), that ideal gives the exact relaxed minimum weight λ min(2g,max(K,g)) before imposing further source conditions: its minimal generator degrees are the degrees of X_0^(gN)Y_0^(min(K,g)N) and Y_0^(KN) when K≥g, or just Y_0^(gN) when K≤g. If Z is discounted, F powers can supply degree at low price inside that ideal without dividing either axis as a polynomial. We do not infer the same bound then. In every case a two-stage construction confined to no-higher-Z outputs at **both** layers is excluded under the stated margins.

## First output-side digit: what really changes

At depth two the universal graph has
```
Z_1 = (∂F/∂X(X_0,Y_0))^p X_1 + (∂F/∂Y(X_0,Y_0))^p Y_1
      + (F(X_0^p,Y_0^p)−F(X_0,Y_0)^p)/p  mod p,
```
where the numerator is computed over the integers with coefficients unchanged before dividing. This follows from the ghost relation at levels zero and one and expansion modulo p². For F=X^d+Y^d and p>d, the last term on the input slice X_1=Y_1=0 is divisible by exactly X_0^d and Y_0^d, since the first and last mixed binomial coefficients divided by p are one. On the *full* graph the derivative terms defeat that apparent axis divisibility. So just setting input tails to zero can manufacture a promising but false test of the two principal ideals. The next source gate is whether the actual higher-coordinate construction cancels those derivative terms while keeping the marked graph tail and its cap.

The [marked weighted staircase](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) motivates keeping the exponents on the physical output. [Coefficient descent versus Witt truncation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/coefficient-descent-vs-witt-truncation/README.md) separates a common field of coefficients from preservation of the needed coordinate. The [named Newton-table analysis](https://github.com/eliottcassidy2000/math/blob/bffa35cedf6642089dc587391198da4392948a47/research/witt_fiber_affine_returns_exact_mixed_newton_code_criterion_20261215.md) similarly distinguishes preservation of addresses from preservation of the space of functions on the fiber. None of these checks supplies the cross-prime comparison required by the [absolute-shtuka target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md).
