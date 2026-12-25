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


## Full fixed-order hierarchy and a rescaled random analytic function

For every integer d≥1, group forest terms of the t=1 normalized likelihood L_n(1) by the excess d=r−c=Σ_l(l−1)m_l. Let A_(n,d) denote that entire Walsh group, including its exact coefficient. The finite-order normal-order theorem now gives, jointly for any finite bank of d,

    n^(d/2) A_(n,d) ⇒ [z^d] F(z),

where

    F(z)=exp(√2 Σ_(l≥2 even) G_l z^(l−1) − Σ_(l≥2 even) z^(2(l−1))).

Indeed the unordered forest coefficient is σ(F) 2^c/(n)_r for fixed r,c, hence after multiplying by n^(d/2) its ordered-slot normalization tends to ∏_l (√2)^m_l/m_l!. The Hermite exponential generating function gives the displayed F. For each fixed d, removing all terms of excess smaller than d from L_n(1) and scaling by n^(d/2) has this same limit: higher excess squared masses are O(n^(-d−1)) in total. To see this, group by multiplicities; use the geometric (e/n)^(r−c) bound below, and sum the factorial-weighted multiplicities. This closes every fixed order, rather than only the first three.

There is even a useful rescaled polynomial process

    F_n(z)=1+Σ_(d≥1) n^(d/2) z^d A_(n,d).

It is a constructed Walsh tilt by excess r−c, NOT the original fugacity tilt. At z=n^(-1/2) it equals L_n(1) exactly. For any disk |z|≤ρ<e^(-1/2), it converges in distribution locally uniformly to F above, and its second moments converge. Here is a uniform tail argument.

For multiplicities m_l let r=Σ l m_l, c=Σ m_l, d=r−c. There are (n)_(r+c)/(2^c ∏m_l!) unordered forests. At t=1 the exact absolute coefficient is at most 2^c/(n)_r (the n−r=0 edge is harmless). Parseval and the falling-factorial inequality from the source give the squared mass of this group after rescaling and weighting by z^d at most

    (2^c/∏m_l!) (e |z|²)^d
      = ∏_l [2(e |z|²)^(l−1)]^m_l/m_l!.

The sum over every bank of nonnegative multiplicities is the exponential of the sum over l; if a=e ρ²<1 it is exp(2a/(1−a²)). This is independent of n. The tail of excess>d0 tends uniformly to zero in L² on |z|=ρ as d0→∞. To strengthen to uniform convergence in probability of the truncation error on an interior disk use the Cauchy integral and Cauchy–Schwarz on the bounding circle. Finite coefficient convergence and uniform tail tightness imply the stated locally uniform distributional convergence. The Gaussian series defining F converges on |z|<1 almost surely (for example all coefficients are eventually bounded by l with probability one). Its mean is one and covariance kernel is

    E[F(z) F(w)] = exp(2 zw/(1−(zw)²)),

with w replaced by its conjugate for the Hermitian second moment. This follows from independent Gaussian exponential moments; the deterministic subtraction is Wick normalization.

The smaller radius e^(-1/2) for the finite-board L² limit is **sharp outside the boundary**. On odd n, take the one spanning even path of length r=n−1, c=1. There are n!/2 such paths and at t=1 the absolute coefficient is exactly 2/n!, because n−r=1. Their combined squared mass in F_n(z) is

    2 n^(n−2)|z|^(2n−4)/n!.

By Stirling this grows exponentially on every fixed |z|>e^(-1/2), however small its excess from that radius. Thus despite a limiting analytic F on the full unit disk, the normalized finite-board polynomials cannot converge there in uniformly integrable square norm. This is not a claim of failure of weak convergence beyond that radius; very rare large values could account for square mass. The exact boundary behavior is a separate test.

This is a concrete discrete-to-continuous dictionary: individual connected even paths give independent Gaussian coordinates, unordered vertex-disjoint forests are Wick monomials, the excess controls the fluctuation scale, and the full Walsh generating function is a normal-ordered exponential. The top-degree finite-board term gives a natural e-based cutoff to the mean-square bridge. No statement about regular tournament conditioning or extremal H follows.


## Critical circle: uniform L² convergence of the truncation tails

The boundary radius ρ=e^(-1/2) is actually included in the square-mass convergence, and the rescaled process converges in distribution in the uniform norm on the **closed** critical disk. The finite polynomial tails vanish uniformly in mean square there. This follows from a two-range exact factorial estimate, avoiding a rough geometric bound that becomes divergent at criticality.

The total squared mass of the (r,c) family on |z|=ρ is at most

    V_(r,c) = (2^c/c!) binom(r/2−1,c−1) (n)_(r+c)/(n)_r² (n/e)^(r−c).

We use r positive even, 1≤c≤r/2, r+c≤n.

**Low-edge range r≤n/2.** Since (n−r)_c≤n^c, the factorial ratio times n^(r−c) is at most n^r/(n)_r. From the increasing function −log(1−x), a left Riemann sum gives

    log(n^r/(n)_r) ≤ n ∫_0^(r/n) −log(1−x) dx ≤ (1−log 2)r.

The last average increases with r/n, and its value at 1/2 is 1−log 2. Since r−c≥r/2, the entire exponential factor is at most exp(−(log 2−1/2)r). Sum the combinatorial factor using

    (2^c/c!) binom(r/2−1,c−1) ≤ 2 r^(c−1)/(c!(c−1)!).

The sum over c is ≤2 exp(2√r) (compare ∑ r^j/(j!)² with (∑(√r)^j/j!)²). Hence for some positive γ and absolute constant C, Σ_c V_(r,c) ≤ C exp(−γr). The bound is uniform in n, with a finite adjustment for small r.

**High-edge range r>n/2.** Write s=n−r, so 1≤c≤s<n/2. Exactly

    (n)_(r+c)/(n)_r² = s! (s)_c / n!.

By the lower Stirling estimate n!≥C⁻¹√n(n/e)^n and binom(r/2−1,c−1)≤(n/2)^(c−1)/(c−1)!,

    V_(r,c) ≤ C n^(-3/2) s!(e/n)^s e^c (s)_c/[c!(c−1)!].

The sum over c of the final factor is at most e s exp(2√(es)), by (s)_c≤s^c and the same factorial-square bound. Also s!(e/n)^s≤C√s(s/n)^s≤C√s 2^(-s). Summing all s gives a uniform finite constant, so the entire high-edge squared mass is O(n^(-3/2)).

For the uniform norm on the critical disk, write a Walsh polynomial as Σ_d B_d (z/ρ)^d, where B_d is the random coefficient including ρ^d. Its sup norm is bounded by Σ_d |B_d|. Different supports are orthogonal within each coefficient. For the high-edge subpolynomial there are at most n possible d, so Cauchy–Schwarz gives E sup²≤n Σ_d E|B_d|²=O(n^(-1/2)). For the low-edge subpolynomial, group by r first: there are at most r possible d at each r, giving L² norm of the sup ≤Σ_r √(r Σ_c V_(r,c)), an exponentially summable series. Excess>d0 entails r>d0. Thus the low-edge excess tail tends uniformly to zero in L² of the sup, as d0→∞, while the high-edge tail vanishes as n→∞. The Gaussian limit F extends analytically well beyond this compact disk, hence its series tails also vanish uniformly almost surely; it has uniformly finite square norm there by a bounding circle inside the unit disk.

Combine finite coefficient convergence with these uniform truncation controls. This proves the closed-disk convergence in distribution and convergence of all pointwise second moments, including the boundary. Coupling with the Gaussian coefficient via finite-dimensional Skorokhod representation is optional; we make no assertion of original-space mean-square convergence to an externally sampled independent Gaussian field. The exterior divergence already proved makes e^(-1/2) the exact closed mean-square radius for this Walsh excess tilt. Weak convergence outside remains distinct.
