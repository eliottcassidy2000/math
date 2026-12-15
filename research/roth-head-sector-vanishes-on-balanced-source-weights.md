# At balanced source weights, Roth's powered-head sector cannot provide the witness

This closes a precise test in the [common integral head matrix](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2ed17308aafbdc23fd2ce9b1b6adc87eb7772efd/research/roth-terminal-head-sector-integral-admissibility-matrix.md). It is an obstruction to that named slice, not to the released proof. No new Lean build is claimed.

## Filtered graph lemma

Let F(X,Y) be homogeneous of degree d over a field and coprime to XY. Let σ substitute Z=F(X,Y). Assign weights a,a,c to X,Y,Z with a>0 and 0≤c≤da. For P of weighted degree ≤γ, every homogeneous component Q_D of σ(P) in ordinary binary degree D has minimum possible presentation weight

    aD − (da−c) ord_F(Q_D).

Indeed the degree-D terms are Σ_j F^j P_(D−dj,j), whose monomials in the source have weight aD−(da−c)j. If c<da, all allowed j are at least max(0,ceil((aD−γ)/(da−c))), so their sum is divisible by that exact power (or more); conversely Q_D=F^j R admits presentation Z^j R. If c=da all presentations of that homogeneous degree have weight aD. The degree-by-degree argument keeps cancellation between the terms at the same degree and does not assume that one term dominates.

Consequently if σ(P) is divisible by X^u Y^v and is nonzero, then γ≥a(u+v). Indeed every nonzero Q_D also has that divisibility, and removing its F factors does not remove any X or Y factors. Thus D−d ord_F(Q_D)≥u+v, and c≥0 gives the bound. This is sharp without additional degree cutoffs. Discounting Z never discounts a prescribed monomial boundary factor coprime to F.

## Apply it to the source's named two-stage slice

The [original M05058:24–31](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M05058.lean#L24-L31) gives the relation Z−F(X,Y) and the point (x,y,F(x,y)). [M10391:36–68](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10391.lean#L36-L68) gives the two factor pairs and weights. Use s=0, λ>0 and the permitted saturated weights (λ,λ,(d−κ)λ) for 0≤κ≤d, with κ the parameter in w428036. Work over Q for the integral slice or any good prime where the two endpoint coefficients of F stay nonzero; this ensures gcd(F,XY)=1. For an irreducible rational binary form of degree ≥2, both endpoints are nonzero.

1. In [the ordinary head recursion from M56484:78–88](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L88), the graph relation dies after σ. At stage one the first factor forces its image to be divisible by Y^K; the second factor is 1. The cap γ₀=λ(K+e−κ(t₀−1)) is strictly below λK by w053542. Thus the entire first-stage image is zero.
2. At stage two the surviving earlier image remains zero. In the new portion the two branches force divisibility by X^(3h) and Y^(3h) together, costing at least 6hλ. Its cap γ₁ is 4hλ and h≥1. Hence the entire second-stage image is also zero.

Therefore the evaluation row kills the common integral head kernel, and also the head slice independently over every such prime, not merely after a determinant-exception bound. The unrestricted nonvanishing theorem explicitly quantifies over these allowed weights. Consequently the head-only reformulation cannot replace that theorem. At primes avoiding the source exclusions and the two endpoint coefficients, a full witness must use at least one genuine higher Witt coordinate in the powered-head monomial frame. This is not a claim that all admissible polynomials syntactically using only head variables lie in the named recursion when inherited from higher-coordinate auxiliaries; the proof concerns the published restricted recursion.

## Why keep these marks

The [weighted staircase translation](https://github.com/eliottcassidy2000/translations/blob/c88b31a98d24f18a5fdb5234680259f8a0c1acf6/absolute-shtuka/weighted-elimination-marked-staircase.md) supplies the filtered substitution view. The [named first-return matching sum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/63c1438ffed6321043c722941ee4dc3032d86239/notes/project11-first-return-box-mixed-characteristic-matching-cost.md) motivates working after cancellations on one named output, rather than counting all available terms. The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) and [problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) separate an admissible common frame from an evaluable witness. Next test: construct a named first higher-coordinate extension and determine which new graph-image relation can evade the 6hλ lower bound, before optimizing height.
