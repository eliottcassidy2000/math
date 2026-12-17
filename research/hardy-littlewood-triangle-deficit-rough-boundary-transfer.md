# Hardy–Littlewood triangle deficit: the square-root roughness boundary

This extends the [unlabelled optimal triangle tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md). It gives an unconditional transfer estimate and a genuinely analytic criterion for the twin-prime bound, not an unconditional proof of that bound.

## Exact arithmetic ledger

Put Y=X+2, T=X/(log X)², and B=floor(2C₂∫₂ˣ dt/(log t)²). Let A count primes p≤X with p+2 prime. For 2≤u≤3 set z=Y^(1/u), and let Rᵤ count primes p≤X for which every prime divisor of p+2 exceeds z. Let Eᵤ count twins with p+2≤z, and Jᵤ count prime triples (p,r,q) with p=rq−2, z<r≤q and rq≤Y. Count squares once. Let Wᵤ sum λ(p+2) over the Rᵤ set, where λ(n)=(-1)^Ω(n) is Liouville's function, counting factors with multiplicity.

Three factors would have product greater than Y because each exceeds Y^(1/3). Thus exactly:
    
    Rᵤ = A − Eᵤ + Jᵤ,    Wᵤ = Jᵤ − (A − Eᵤ),    Rᵤ − Wᵤ = 2(A − Eᵤ).

This parity read distinguishes prime from semiprime on the rough domain. It is not an assertion of parity equidistribution.

## Unconditional transfer at the square-root boundary

Uniformly for 2≤u≤3,
    
    0 ≤ Jᵤ ≪ T [log(u/2) + 1/log X],
    |Rᵤ−A| ≪ T [u−2 + 1/log X].

For fixed prime r in (z,√Y], sieve the forms q,rq−2 for q≤Y/r. At odd ℓ≠r two distinct residues are forbidden, at r only one, and at 2 only one. The two-form singular product is therefore 2C₂(r−1)/(r−2), bounded absolutely. The [Selberg upper-bound sieve for affine forms](https://arxiv.org/abs/math/0405581) gives O((Y/r)/log²(Y/r)) with absolute constant in this setup. For uniformity, the residue-class counts have errors at most the number of forbidden classes. At a sifting limit that is a sufficiently small fixed power of Y/r, the standard Selberg error is smaller than this bound and all prime values counted exceed the limit (q≥r>Y^(1/3), rq−2>q for large X). No bound depending on the coefficient r is needed. Since Y/r≥√Y, sum O(T/r); the prime reciprocal sum on (z,√Y] is log(u/2)+O(1/log X) by Mertens. Finally Eᵤ≤√Y=o(T/log X).

Write F(d)=|d|(|d|+1)/2, so the actual and rough clocks have deficits Δ=F(A−B) and Δᵤ=F(Rᵤ−B). Since 0≤√[k(k+1)]−k<1/2 for k≥0,

    |√(2Δᵤ) − √(2Δ)| ≤ |Rᵤ−A|+1/2.

Their orders differ by 2|Rᵤ−A|. This gives a quantitative bound on the triangle read, not just a qualitative comparison of almost-prime and prime counts.

## What would settle the bound

* For **any** moving threshold u(X)→2 with 2≤u(X)≤3, the target Δ=o(N²) holds iff Rᵤ(X)/B(X)→1. Here N=2(A+B)+3, so Δ=o(N²) is equivalent to A/B→1. The transfer error is genuinely little-oh of the main term B∼2C₂T.
* An equivalent **fixed-threshold boundary law**, with the order of limits as written, is:
    
      lim_(u↓2) limsup_(X→∞) |Rᵤ(X)/B(X)−1| = 0.

  Both directions follow from the uniform estimate, since the two normalized errors differ by at most O(u−2)+o(1). In particular a shifted-prime Buchstab law Rᵤ/B→1+log(u−1) on a sequence of fixed u>2 tending to 2 would suffice. The stronger interior formula is a prediction, not proved here. Its log(u−1) comes heuristically from treating q and rq−2 jointly and integrating dt/[t(1−t)] over 1/u<t<1/2, where t=log r/log Y. The uniform two-form **asymptotic** one would need for that calculation is not the Selberg upper bound.
* A different conditional route uses [Heath-Brown's exceptional-zero theorem and later quantitative improvements](https://academic.oup.com/imrn/article/2023/23/20337/7111993). In the quoted range q^250≤t≤q^500, a real zero 1−1/(η log q) yields Σ_(n≤t) Λ(n)Λ(n+2)=2C₂ t+O(t/log log η). For q^300≤X≤q^500 and sufficiently large q, apply at X and X/(log X)^4; discard the smaller range at cost at most X/(log X)^4 **for unweighted counts**, and prime powers at cost O(√X log³X) in the weighted sum. On the retained range the two log weights are log X+O(log log X). This yields
    
      |A/B−1| ≪ 1/log log η + log log X/log X,

  and hence Δ/N² is bounded by a constant times the square of that error plus 1/B. Increasing η along exceptional-zero windows gives a vanishing normalized deficit on those scales, not a bound on all scales. Dirichlet GRH would preclude these exceptional zeros, not supply this input.

A finite model shows exactly which information the one-point GRH register forgets. For any squarefree wheel M divisible by 6, pick a residue a with a,a+2 both coprime to M by CRT. At two slots separated by M, keep the left column 10; the right column can be 10 or 01. Both versions have identical counts in every residue class modulo every divisor of M and are wheel-admissible, but the joint count is one or zero respectively. This does not produce actual primes or rule out every implication of GRH. The [Polymath discussion of generalized Elliott–Halberstam](https://terrytao.wordpress.com/2014/01/28/polymath8b-vii-using-the-generalised-elliott-halberstam-hypothesis-to-enlarge-the-sieve-support-further/) describes a separate parity-sensitive route using prime constraints on a determinant equation.

## Archive transfers

1. [Missed interaction](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd): preserving all proper projections does not preserve a mixed read. Here the two marginal counts miss the matched-site product. The Liouville read separates prime from semiprime on a *rough* domain, not on all integers.
2. [Prime-ending circulation](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e): conservation of residue histograms does not determine transitions. The two-slot construction is the fixed integer-gap analogue, not a claim about consecutive-prime index lags.
3. [Pollock local densities](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9): local sieve factors price admissibility but are not a coverage theorem. Here they furnish the uniform upper bound for the discarded layer; they do not calibrate the retained layer.

## Finite replay

A smallest-prime-factor sieve through 2,000,002 checked 1,429,512 prime/cutoff incidences at X=10,000, 100,000, 1,000,000, 2,000,000 and u=2, 2.02, 2.1, 2.25, 2.5, 2.9. It verified both exact ledger identities and that every composite counted had two prime factors. At X=2,000,000 there are A=14,871 twins; the semiprime contributions J are 0, 13, 336, 1,426, 3,723, 7,141, respectively. These are arithmetic checks, not asymptotic evidence at the conjectural precision.
