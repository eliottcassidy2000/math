# Named even-path forests have a Wick–Hermite limit

**PROVED:** for independent fair arc orientations, all fixed even-path Walsh forest sums converge jointly to explicit Hermite polynomials in independent standard Gaussians. The joint convergence follows in L² after replacing those polynomials by the corresponding finite-board normalized path sums. This is a forest-level extension of the independent single-path mixed-moment limit and gives second- and third-order fluctuations of the Hamilton likelihood.

## Definitions and source

For i≠j let ε_ij=-ε_ji be fair signed arc variables independent over unordered pairs. A simple undirected path P of even length l≥2 has character χ_P=∏ε_ij along a chosen traversal. Reversal multiplies by (-1)^l=1, so the character is well-defined. Distinct path edge sets give orthogonal Walsh monomials (including the deterministic traversal sign); each has mean zero and square one. Let N_l=(n)_(l+1)/2 be the number of these paths, and X_l=N_l^(-1/2)Σ_P χ_P.

For a fixed finite multiplicity list m=(m_l), define Y_m by summing products of characters over **ordered slots of each length** with the paths in all slots vertex-disjoint, divided by ∏ N_l^(m_l/2). If an unordered forest is counted instead, divide Y_m by ∏m_l!. Named slots are the sidecar. Let H_j be the probabilists' Hermite polynomials (H_0=1, H_1=x, H_2=x²−1, H_3=x³−3x).

The exact even-path forest expansion and all-degree tail were established in [the fugacity fluctuation note](https://github.com/eliottcassidy2000/each-problem/commit/9d95bdb5a7ceeb5144286b16dc00fee382dac786). The March [path-reversal degree drop](https://github.com/eliottcassidy2000/math/commit/5687d76c1c1fe69e7ba217917d737937df668203) is the older signed pairing mechanism; the [injective motif reduction](https://github.com/eliottcassidy2000/math/commit/f3a564318d610436caeb233a7724a5347c64bdc4) distinguishes vertex labels lost in projection. Compare also the [fourth Pasch moment](https://github.com/eliottcassidy2000/math/commit/b331e5372e2e1d206edc3e8412142d760aa58346): there the surviving contact is a genuine nonuniversal graph count, not a Gaussian pair.

## Wick diagrams and named-block restriction

In any product of q signed simple path characters, let L be the sum of all path lengths, counting repetitions. Nonzero expectation requires every underlying edge to appear with even multiplicity. For the union graph, e≤L/2. A connected component needs at least two marked paths: a single simple path cannot repeat an edge. Thus number of components c≤q/2. Its vertex count v≤e+c≤(L+q)/2. For fixed lengths the number of labelled tuples of any given equality pattern is O(n^v), whereas the product of the normalizers is asymptotic to a positive constant times n^((L+q)/2). There are only finitely many equality patterns, hence terms with strict vertex deficit vanish.

Equality requires each component to be a tree, exactly two marked paths in the component, and each edge used twice. Those two paths are the SAME undirected path with the SAME length. Their signs square to one. The surviving components are vertex-disjoint. For each prescribed same-length pairing the number of choices is asymptotic to the product of N_l over pairs: sequentially selecting disjoint paths loses only O(1/n) for fixed path bank and fixed moment order. After normalization each pairing has limit one. Odd total number of path slots cannot attain equality.

For products of single-slot X_l this gives the ordinary joint Gaussian moments, with independence across lengths. The multivariate method of moments applies by Gaussian moment determinacy (or Cramér–Wold for the Gaussian linear combinations). This also explains the independently obtained two-path conclusion.

For a product of Y_m factors and X_l factors, the same proof applies except no two slots from the same Y factor may be paired, since those slots must be vertex-disjoint. Hence one counts precisely the same-length Wick pairings **with no within-factor pairing**. This is the normal-order rule for Hermites; it follows directly by differentiating exp(tG−t²/2), since the generating function for any product of such factors is exp(Σ_{i<j}t_i t_j). Consequently for every finite fixed m and polynomial R in the X bank,

    E[Y_m R(X)] → E[(∏_l H_(m_l)(G_l)) R(G)],
    E[Y_m²] → ∏_l m_l!.

The second limit follows by pairing the two sets of labeled slots. All moments of X converge, so E[(∏H_(m_l)(X_l))²] has the same limit. Take R=∏H_(m_l) and subtract three terms to get the stronger statement

    ||Y_m − ∏ H_(m_l)(X_l)||_2 → 0.

Thus the jointly convergent finite-forest bank is a polynomial image of the joint Gaussian X limit, despite the possible moment-indeterminacy of high-degree polynomial images. No such determinacy assumption is needed. This is not ordinary powers of path sums: excluding within-factor contacts removes precisely the self-contractions.

## Fugacity and score residual

Write W_l=Σ_P χ_P, L_n(t)=Z_T(t)/E Z_T(t), with Z the weighted odd-cycle pack polynomial. The source coefficient asymptotics give for fixed t>1, u=t−1,

    n^(5/2)(L_n(t)−L_n(1)) = 2√2 u(X_2−X_4)+o_(L²)(1).

Moreover √n(L_n(1)−1)=√2 X_2+o_(L²)(1), since its single-wedge coefficient is exactly 2/(n)_2 and every marked forest other than one wedge contributes square mass O(n^-2) in total. Indeed the source count is (n)_(r+c) binom(r/2−1,c−1)/(2^c c!) and the coefficient at t=1 is σ(F)2^c/(n)_r, apart from the harmless boundary a_0(1)=1 instead of2, whose absolute factor is ≤1. The sum of r≥4 masses is O(n^-2) by the same tail bound.

The normalized score statistic is exactly the wedge: Σ_i (Σ_j ε_ij)² = n(n−1)−2W_2. Thus subtracting 2u√n(L_n(1)−1) from the fugacity difference yields a limit −2√2 u G_4 independent of the leading Hamilton √2 G_2. This is a linear least-square residual in the limiting uniform-board covariance, not a conditional law for exactly regular scores.

## Two further Hamilton likelihood scales

Use unordered forest sums W_[2,2] and W_[2,2,2], whose ordered slot versions are 2! and 3! times those sums. Since t=1 coefficients satisfy exact 2^c/(n)_r for fixed r,c at large n, the second scale is

    n [L_n(1)−1−2 W_2/(n)_2] ⇒ H_2(G_2).

The sole contribution at squared scale n^-2 is two disjoint wedges (r,c)=(4,2), whose coefficient is 4/(n)_4. Its normalized expression is n*4*N_2/(2!(n)_4) Y_(2,2)→Y_(2,2). Every remaining family has r−c≥3. For r≥8, the source absolute tail sums to O(n^-4); finite lower degrees are checked by r−c directly.

At the third scale, after removing that exact two-wedge term,

    n^(3/2) [L_n(1)−1−2 W_2/(n)_2−4 W_[2,2]/(n)_4]
       ⇒ √2 G_4 + (√2/3) H_3(G_2).

Only (4,1) and (6,3) have r−c=3. The first coefficient 2/(n)_4 multiplies W_4≈sqrt(N_4)X_4, giving √2. The latter coefficient 8/(n)_6 multiplies N_2^(3/2)Y_(2,2,2)/3!, giving √2/3. At scale n^-3 all others have smaller squared mass as above. The third limit has variance 2+6·(2/9)=10/3, but is NOT Gaussian: it adds an independent Gaussian to a nonzero cubic Hermite. The second and third scales are jointly realized as polynomials of the same G_2,G_4, not independent layers. This illustrates why orthogonality of different Walsh supports is not automatically independence when the support is disconnected.

## Boundary and next test

Uniform independent orientation is essential: all signed characters in the moment proof use independent edge expectation. Conditioning on all scores breaks this cancellation and the proof cannot justify a conditional regular-tournament CLT. Nor does it control growing forest lengths or optimize Hamilton paths. The next test is whether exact conditioning suppresses the disconnected Hermite hierarchy while retaining the singleton four-path fluctuation. A graph of repeated vertices, or two paths sharing an edge, is not a legal vertex-disjoint forest; the overlap corrections are exactly what normal ordering removes.
