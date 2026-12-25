# Full random Hamilton skewness reverses the leading Walsh shell

For a uniformly random labeled n-vertex tournament T define W=H(T)/(n!/2^(n−1))−1. Let L be its degree-two Walsh projection, the score-energy observable in [Transfer 415](https://github.com/eliottcassidy2000/each-problem/commit/0e630fbcd9dde10912e07da90d6f7d24a1ef6fbc). The peer's negative skewness of L does **not** extend to W. The exact asymptotic leading moments of the complete Hamilton count are
  Var(W)=2/n+O(n^−2),
  E W³=4/n²+O(n^−5/2),
  E[(W/√Var(W))³]=+√2/√n+O(n^−1).
In contrast L alone has standardized skewness −2√2/√n+O(n^−3/2). The sign reversal comes from the literal degree-four forest of two disjoint wedges. More generally for each fixed odd m≥3,
  E[(W/√Var W)^m] = binom(m,3)(m−4)!! √2/√n + O_m(n^−1)
with (−1)!!=1. This is a moment correction, not a distributional Edgeworth expansion or extreme-H estimate.

## 1. All higher shells have a summable L^p envelope
The March [S35c4 Walsh proof](https://github.com/eliottcassidy2000/math/commit/2ec0342397eb05711cc155c4dfc81bbb75cce8e3) supplies the exact coefficients. For completeness select a set F of arcs in the expansion over a uniform permutation. A nonzero monomial must be a disjoint union of path blocks of even length; odd path reversal cancels, non-path supports cannot occur in a Hamilton order. If F comprises 2k arcs and c such blocks, its coefficient has magnitude 2^c/(n)_(2k), where (n)_j=n(n−1)...(n−j+1), with sign the product of signed traversals. Collapse each path, choose an orientation for each even block, and permute the n−2k items to get the coefficient exactly. The number of these supports is
 (n)_(2k+c) binom(k−1,c−1)/(2^c c!),
by composing k into c positive half-lengths, labeling their paths, then forgetting reversals and block order. This vanishes when 2k+c>n.

Writing W_(2k) for the shell and using Walsh orthogonality therefore gives exactly
  ||W_(2k)||₂² = (1/(n)_(2k)) Σ_c (n−2k)_c 2^c binom(k−1,c−1)/c!.
For all possible k, (n)_(2k)≥(n/e)^(2k): the geometric mean of the largest 2k integers is at least that of all n, and n!≥(n/e)^n. Since c≤k, the numerator is at most n^k·2·3^(k−1). Thus ||W_(2k)||₂²≤(3e²/n)^k uniformly through the maximum shell, not just fixed k.

The standard Bonami bound (see [O'Donnell, chapter 9](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=247)) gives ||W_(2k)||_p≤(p−1)^k||W_(2k)||₂ for fixed p≥2. It suffices to use even integer p=2m: the two-point inequality follows by comparing binom(2m,2j)≤binom(m,j)(2m−1)^j, then decomposing f=g+xh, using Minkowski on g²+(2m−1)h² and induction on the number of variables (deg h≤deg f−1). Consequently for every fixed finite p, ||W_(2k)||_p≤(C_p/√n)^k. In particular the sum of all shells of degree≥6 is O_p(n^−3/2) in L^p. No uncontrolled high-degree remainder in cubic expectation.

## 2. Degree-four shell, including the lost cross term
Let v=E L²=2(n−2)/(n(n−1)). Then for every fixed p,
  W_4 = (L²−v)/2 + O_{L^p}(n^−3/2).
Proof in L² suffices, since the difference has degree≤4 and the same Bonami inequality applies. On a support of two vertex-disjoint two-edge wedges, its coefficient in W_4 is 4/(n)_4 times the product of their signs; in L²/2 it is 4/(n)_2² times the same sign. The difference is O(n^−5), and there are O(n^6) such supports, giving O(n^−4) squared norm. The remaining degree-four supports in either polynomial have at most five physical vertices (overlapping wedge vertex sets, or one four-edge path), with O(n^5) possibilities and coefficients O(n^−4); squared norm O(n^−3).

The degree-two part of L² results when two wedges share exactly one physical arc g. For two output arcs e,f that are incident, there are O(n) possible common incident g, so each coefficient is O(n^−3), on O(n³) pairs. For disjoint e,f there are at most four such g, coefficient O(n^−4) on O(n⁴) pairs. Squared norms are O(n^−3) and O(n^−4), respectively. The degree-zero component is exactly v. This establishes the claimed approximation; together with the higher shell bound,
  W=L+(L²−v)/2+O_{L^p}(n^−3/2).

The exact third moment of L from Transfer 415 is −8(n−2)(n−4)/(n²(n−1)²)=−8/n²+O(n^−3); its fourth cumulant is O(n^−3), hence E L⁴=3v²+O(n^−3). Expand the cube in the last approximation, use Hölder and the uniform shell bounds:
  E W³ = E L³ + (3/2)(E L⁴−v²) + O(n^−5/2)
        = −8/n² + 12/n² + O(n^−5/2).
Variance follows independently by orthogonality. This proves the sign reversal.

## 3. All fixed connected cumulants of the leading shell and odd moments of the full count
Let x be the independent edge signs, B the oriented K_n incidence matrix, C=B^tB−2I, so L=−x^t C x/[n(n−1)]. Compare with a vector of independent standard Gaussians g. For cumulant order r≥2 fixed, expand in r two-coordinate factors C_ef x_e x_f. A nonzero cumulant requires that the dependency multigraph on physical arc variables be connected and that each variable have even total degree (otherwise every product in its moment-cumulant expansion vanishes). Thus it has at most r distinct arc variables. If exactly r, every degree is two; the connected multigraph is a cycle (r=2 gives a double edge). Every involved variable appears at most twice, so its cumulant contribution is identical for Rademacher and Gaussian inputs. If at most r−1 arc variables are present, the connected incidence condition means at most r underlying physical vertices, so there are O_r(n^r) assignments and each contribution is bounded by a fixed constant. The cumulant difference for x^tCx and g^tCg is O_r(n^r).

Since C has eigenvalues n−2 (multiplicity n−1) and −2 (multiplicity binom(n,2)−n+1), the Gaussian cumulant is 2^(r−1)(r−1)! tr(C^r). Therefore
 κ_r(L) = (−1)^r 2^(r−1)(r−1)! n^(1−r)+O_r(n^−r).
After dividing by √v, the variance is one and κ_r(L/√v)=(−1)^r 2^(r/2−1)(r−1)! n^(1−r/2)+O_r(n^−r/2). In the moment-cumulant expansion, fixed even moments are Gaussian up to O(n^−1), while a fixed odd m has as its order n^−1/2 term one triple cumulant and (m−3)/2 pairs, giving N_m=binom(m,3)(m−4)!! possible partitions. Thus E(L/√v)^m=−2√2 N_m/√n+O_m(n^−3/2). Writing Z=L/√v, the full approximation normalized by √v is Z+(√v/2)(Z²−1)+O_{L^p}(n^−1). For odd m the nonlinear term adds m(√v/2)(E Z^(m+1)−E Z^(m−1)) =3√2 N_m/√n+O_m(n^−3/2). Changing √v to √Var W changes only O_m(n^−1). This proves the general odd-moment correction.

The [named skeleton archive](https://github.com/eliottcassidy2000/math/commit/b29aa80095e158509bba0d3ef850005a9810b6ae), [Schur-convex score regularity](https://github.com/eliottcassidy2000/math/commit/2068dcad9dba755ded2c376705971f843aeb5c81), and [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) distinguish leading scalar observers from overlapping named corrections. The Collatz [unit-cut moment criterion](https://github.com/eliottcassidy2000/math/commit/2f69e7a43543cb1d32306e9fda92b4da627951a8) has a different tail problem: in the tournament cube the uniform hypercontractive envelope closes all fixed moments, whereas strict-prefix clock control alone does not pay a physical suffix tariff.
