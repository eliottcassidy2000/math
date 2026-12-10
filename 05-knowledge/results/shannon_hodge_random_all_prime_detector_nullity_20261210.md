# The random chart nullity law in every fixed degree below the characteristic

This extends the [quadratic projective detector law](shannon_hodge_random_quadratic_detector_rank_law_20261210.md) to the homogeneous degree-(p−1) Hodge split-line detectors at every fixed prime. It concerns random chart selection in an algebraic evaluation code, not actual geometric erasure mechanisms.

Fix a finite field F_q of characteristic p and a degree 1≤d<p. Take either (i) homogeneous degree-d forms on F_q^m evaluated on random projective points, or (ii) all polynomials of total degree at most d on F_q^m evaluated on random affine points. Let D be the corresponding polynomial dimension respectively binom(m+d−1,d) or binom(m+d,d). Sample D+s points, with s a fixed integer and m→∞, with or without replacement. The full nullity law converges in total variation to the iid uniform matrix law
```
Pr(nullity=h) → q^(−h(h+s)) · P_∞/(P_h P_(h+s)),
P_j = product_{i=1}^j (1−q^(−i)),
h≥max(0,−s).
```
In particular sampling inside one fixed affine projective chart also has this law: dehomogenization identifies its homogeneous degree-d space with the affine degree-≤d space in one less variable.

## Counting biased words using polarization

The case d=1 is immediate by iid linear sampling, or the same elementary first-moment argument below. For d≥2 take any fixed nontrivial additive character ψ. Let ε=m^(−d−3). Call a polynomial biased if |E_x ψ(f(x))|≥ε. The d-fold additive derivative gives a multilinear tensor T_f, independent of its basepoint x. Repeated Cauchy–Schwarz gives
```
|E ψ(f(x))|^(2^d) ≤ E_{h_1,...,h_d} ψ(T_f(h_1,...,h_d)).
```
The right hand side is nonnegative (average in the last variable). Hence strongly biased forms have tensor analytic rank O_d(log m). By the polynomial analytic-to-partition rank theorem of [Janzer](https://arxiv.org/abs/1902.11207) and [Milićević](https://arxiv.org/abs/1902.09830), their tensors have partition rank at most (log m)^O_(q,d)(1).

A partition-rank-one tensor is a product of two multilinear factors on complementary nonempty subsets of the d slots. For any such split, both factors use at most d−1 slots, so all such tensors number at most 2^d q^(2 m^(d−1)). Consequently the number of candidate tensors of the claimed partition rank is q^(O_(q,d)(m^(d−1)(log m)^C)), which is q^o(D). The degree-d homogeneous part is determined by T_f: evaluate diagonally and divide by d!, a unit since d<p. In the affine case there are an additional q^O_d(m^(d−1)) possibilities for lower-order terms; this is absorbed. Thus the full biased family has cardinality q^o(D). This is the only tensor-theoretic input. In the degree-one affine case, the biased family consists of constants and also has size q^o(D).

## From the exceptional family to the iid law

For a fixed k and each k-space U of words, put B=span of the biased words in U and t=dim B. Character orthogonality gives its common one-point zero probability
```
ρ(U) = q^(t−k)ρ(B) + O(ε).
```
When t=0 this is q^−k(1+O_q,k(ε)); after D+s samples the relative error is o(1). If t≥1, a nonzero polynomial of B vanishes on at most a d/q proportion by Schwartz–Zippel, so ρ(B)≤d/q<1. The number of U with this parameter t is at most q^(o(D)+(k−t)D), by choosing a biased basis of B and then extending. Their total contribution to the expected Gaussian-binomial kernel moment is at most q^o(D)(d/q+o(1))^(D+s)·q^(-(k−t)s), summed over finitely many t; it tends to zero. All other k-spaces behave uniformly like the iid ensemble. Thus E[nullity choose k]_q→q^(−k(k+s))/P_k for every fixed k. The [truncated q-binomial inversion proved for quadratics](shannon_hodge_random_quadratic_detector_rank_law_20261210.md) depends only on those limits and converts them to the displayed law. Repeats and projective zero-vector normalization have probability O((D+s)²q^−m)=o(1), so sampling with or without replacement is equivalent for this purpose.

For the split-line chart bank in Brauer rank p²+1 the evaluation degree is p−1. The theorem is asymptotic at fixed p with the number of variables increasing, or applies to larger same-degree chart families where the detector is identified with such projective evaluations. It does not assert a uniform-in-p error or an exact probability at the single rank p²+1.
