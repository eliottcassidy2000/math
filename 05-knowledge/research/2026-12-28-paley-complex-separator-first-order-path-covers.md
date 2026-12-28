# Paley path-cover asymptotics: a first-order central-seam sign

2026-12-28. The order of a doubly regular tournament is denoted by n; the Paley examples have prime-power order n congruent to 3 modulo 4. The following is an asymptotic theorem, not a finite-order sign assertion or a resolution of Chan–Pak.

Let S be its skew sign matrix: zero diagonal, S_ij=1 for i→j, -1 otherwise. Thus S1=0 and SS^T=nI-11^T. Put μ=n!/2^(n-1), H=number of Hamilton paths. For ordered covers by k nonempty disjoint directed paths write Q_k^+ (and Q_2=Q_2^++2H if empty paths are allowed).

**Theorem.** Uniformly on compact subsets of the complex plane,
\[
R_n(z)=\frac1{n!}\sum_{\pi}\prod_{i<n}(1+zS_{\pi_i,\pi_{i+1}})\longrightarrow e^{z^2}.
\]
Consequently, for every fixed k≥2,
\[
\frac{Q_k^+}{H}=2^{k-1}\binom{n-1}{k-1}
\left(1-\frac{2(k-1)}{n-1}+o(n^{-1})\right).
\]
In particular Q_2/(nH)=2-4/n+o(1/n). For an arc-transitive doubly regular shore (in particular Paley), the singleton-apex central-arc difference, in the convention 2(Q_2−2nH)/(n(n−1)), is asymptotic to −8H/n² and hence eventually negative. This distinguishes the two signs that a leading-order ratio of 2 could not distinguish.

## 1. Separator and its real limit

Use one extra vertex, N=n+1, with separator-to-old and old-to-separator entries 1/n; separator diagonal zero; old block (11^T−I+zS)/n. Call this matrix D(z). Its row and column sums are one even for complex z. Let J_m=11^T/m. B=D−J_N has entry bound O_R(N^-1), operator norm O_R(N^-1/2), and bounded Frobenius norm on |z|≤R. These follow by splitting into the skew block and the real separator/baseline matrix; the latter has norm O(1/n) on the centered space. Its trace is −1. On the real interval [0,1], D is nonnegative. There tr B²→−z², and ||B||_F²→z².

Writing cyc for the sum of products over directed Hamilton cycles (permutations consisting of one cycle),
\[
\frac{N^N}{(N-1)!}\operatorname{cyc}D(z)
=(N/n)^N R_n(z).
\]
Delete the separator from a cyclic order to see this directly. For real z∈[0,1], Proposition 5.1 of Alexander Divoux and Shouda Wang, [A determinant approximation for dense doubly stochastic matrices](https://arxiv.org/html/2610.23755v1), applies: the entry bounds and vanishing operator norm give the required spectral and flatness conditions. Its determinant approximation, expanded by trace series (the terms of order ≥3 are o(1), since ||B||_F is bounded and ||B||→0), yields e^(1+z²) for the normalized cycle sum. Since (N/n)^N→e, this gives R_n(z)→e^(z²) on the real interval.

A real interval limit alone does NOT imply a derivative limit at 1. We give the missing complex bound separately; no positivity assumption is extended to complex matrices without proof.

## 2. Complex permanent bound

**Lemma.** Let C be a complex m by m matrix with C1=C^T1=0, max |C_ij|≤A/m and ||C||≤K/√m. Then |per(J_m+C)|≤C(A,K)m!/m^m, uniformly for m sufficiently large.

Here is the extension of the rook-polynomial argument in Divoux–Wang, §3. Their Gaussian moment identity and their Lemma 3.7 count pairings for complex symmetric covariance, so the following use does not require C to be real. Factor C=UΣV* by SVD, take standard circular complex Gaussian g and set X=UΣ^(1/2)g, Y=overline(V)Σ^(1/2)overline(g). Then E XY^T=C, E XX^T=E YY^T=0; the coordinates of X and Y each sum to zero, and ||X||²=||Y||²=q=g*Σg.

The rook polynomial P_C(s)=E ∏(1+√s X_i)∏(1+√s Y_i) is a polynomial in s by Wick pairing; the normalized permanent is E P_C(m/T) for independent T∼Gamma(m+1,1). Indeed the kth rook coefficient is multiplied by m^k(m−k)!/m!.

For s∈[1/2,2] prove uniform boundedness using the quadratic-removed function
\[
F_s(t)=P_C(st)\det(I-s^2t^2C^TC)^{1/2},
\]
with the branch equal to 1 at t=0. Put Ω=[[0,stC],[stC^T,0]]. The formal Gaussian removal identity (Lemmas 3.5–3.6) writes F_s as the product expectation of r(w)=(1+w)exp(−w+w²/2) with covariance Ω(I+Ω)^−1. Each r has no terms of degrees 1 or 2. All identities extend algebraically coefficientwise; this avoids an assertion of positive complex Gaussian covariance.

For completeness the coefficient estimate used here is the pairing bound of Lemma 3.7. If the jth covariance coefficient has every entry bounded by A'/m times θ^(j−1), θ<1, then the kth coefficient f_k of F_s is bounded in modulus by
\[
\sum_{E=1}^k\sum_{v\le 2E/3} C_0^E(E/m)^{E-v}
\binom{k-1}{E-1}\theta^{k-E}.
\]
The constants absorb the 2m coordinates and the absolute Taylor coefficients of r; E is the number of pairings and v the number of occupied coordinates, hence 3v≤2E. The covariance coefficient condition follows from the entry bound for C, row/column Euclidean norms O(1/√m), and the intervening powers of the off-diagonal block (norm O(1/√m)); transposition preserves the complex operator norm. A fixed θ<1 works for all sufficiently large m after increasing A'. Summing k≤L√m gives o(1): first sum k≥E in the binomial-geometric factor, obtaining (1−θ)^−E, and then use E−v≥E/3 and E/m≤L/√m. The extra factor from the v sum is polynomial in E and harmless.

For the remaining coefficients, fix a circle |t|=b>1. The centered coordinate sums and arithmetic-geometric mean give pointwise
\[
|\prod(1+\sqrt{st}X_i)\prod(1+\sqrt{st}Y_i)|
\le (1+|st|q/m)^m\le e^{2bq}.
\]
Since ||Σ||=O(m^-1/2) and tr Σ≤√m ||C||_F=O(√m), E e^(2bq)=e^O(√m). The determinant and its reciprocal are uniformly bounded on this circle by ||C^TC||_*≤||C||_F² and ||C^TC||→0. Cauchy's bound on f_k, now with L sufficiently large, makes the k>L√m tail at t=1 o(1). Thus P_C(s) is uniformly bounded on [1/2,2].

Finally for the gamma expectation outside T∈[m/2,2m], the same pointwise estimate gives (1+q/T)^m. Multiplying by the gamma density and shifting T to U=T+q bounds the tail by
\[
E[e^q \Pr(U-q\notin[m/2,2m],\, U\ge q\mid q)].
\]
Here U is independent Gamma(m+1,1). Split at q≤εm with fixed ε<1/4: gamma concentration gives e^(-cm) times E e^q=e^O(√m). Above εm use E e^(2q)=e^O(√m) to absorb e^q. Both vanish. This proves the bound.

## 3. Complex near-balanced minors

Suppose D=J_N+B, B centered with max entry A/N and operator norm K/√N (uniformly in a fixed complex disk). Let U have k≤δN vertices, m=N−k; set Q=(N/m)D[U^c]=J_m+C. Then max|C_ij|=O(1/m), ||C||=O(N^-1/2). The row and column residual vectors u=C1,v=C^T1 obey
||u||+||v||=O(√(k/N)), by applying B (or B^T) to the omitted indicator vector.

We can balance Q using complex diagonal multipliers close to one. Let P=I−J_m. In the mean-zero ball ||y||≤K'√(k/N), define
\[
x(y)=-\log(Qe^y),\qquad F(y)=P[-\log(Q^Te^{x(y)})].
\]
All exponentials and logarithms are coordinatewise. With K' fixed sufficiently large and δ sufficiently small these are the analytic branches near one: x and the raw second log each have Euclidean norm O(√(k/N)). To see this, write Qe^y=1+u+Q(e^y−1); ||Q||=O(1), and the small ball makes logs Lipschitz. At zero ||F(0)||≤K_0√(k/N). On mean-zero directions w, the derivative of x has norm O(N^-1/2)||w|| because Q diag(e^y)w decomposes into C diag(e^y)w and J_m(diag(e^y)−I)w; the latter has norm ≤||e^y−1||₂ ||w||₂/√m. The other log derivative is bounded. Therefore F is a contraction with constant O(N^-1/2), maps this ball into itself, and has a fixed point. For k=0 take x=y=0.

At the fixed point Q'=diag(e^x)Q diag(e^y) has row sums one, and its column sums are a common constant; summing entries makes that constant one. Its centered part satisfies the conditions of §2: entry bounds from the diagonal factors, norm bound from the small C and the rank-one difference diag(e^x)J_m diag(e^y)−J_m, which has norm O((||x||+||y||)/√m).

Let s=∑(x_i+y_i). Expand the exact identity 1^TQ'1=m. Since u,v and x,y have norms O(√(k/N)), the terms x^Tu,y^Tv are O(k/N). The quadratic remainder is bounded using max |Q_ij|=O(1/m) and ||x||²+||y||²=O(k/N). Thus
s=−1^TC1+O(k/N).
By centering, 1^TC1=(N/m)∑_{i,j∈U} B_ij, of modulus O(k²/N). Applying §2 and undoing the scalar normalization and multipliers gives
\[
|\operatorname{per}D[U^c]|\le C\frac{m!}{N^m}\exp(C(k^2+k)/N).
\]
For k≤δN, N^k m!/N!≤exp(O(k)). For k>δN we can instead use the immediate bound m!(A'/N)^m with A' fixed, giving normalized permanent N^N|per|/N!≤exp(O(N)), even at m=0.

## 4. Uniform cycle bound and derivatives

Use Liu's determinant-permanent identity (also used in Divoux–Wang §5), a polynomial identity valid over C:
\[
\operatorname{cyc}D=\frac1N\sum_{\varnothing\ne U}|U|(-1)^{|U|-1}
\det D[U]\operatorname{per}D[U^c].
\]
Hadamard's inequality and the binomial bound yield
\[
\sum_{|U|=k}k|\det D[U]|\le k(Ce/\sqrt k)^k.
\]
The normalized cycle sum N^N cyc/(N−1)! is bounded by summing these quantities times the normalized permanent bounds of §3. For k≤δN the resulting bound k(C'/√k)^k is summable; for k>δN the superexponential decay absorbs exp(O(N)). Hence the R_n are uniformly bounded on every fixed closed disk. Montel's theorem and the identity theorem now imply compact-uniform convergence to e^(z²), since every subsequential holomorphic limit agrees with it on the real interval. Cauchy's integral formula gives convergence of all fixed derivatives, in particular R_n'(1)→2e and R_n(1)→e.

## 5. Read the first-order correction

Let N_j count orders with exactly j backward consecutive arcs. H=N_0 and Q_2^+=(n−1)H+N_1. Differentiating the defining product at 1 gives
\[
R_n'(1)=((n-1)H-N_1)/(2\mu).
\]
Therefore Q_2−2nH=−2μ R_n'(1), and H/μ→e establishes the stated sign and ratio. The earlier singleton-apex central-arc formula on arc-transitive shores is in [the prior central shore calculation](https://github.com/eliottcassidy2000/each-problem/commit/d13fad2c8e81a3f929c5ea096bcaf3a2824ca490).

More generally an order with j defects must cut at those j locations; its other cuts are free. Thus
\[
\sum_{k=1}^n Q_k^+u^{k-1}
=\mu(1+2u)^{n-1}R_n((1+2u)^{-1}).
\]
At fixed k, the Taylor expansion about z=1 has leading term H 2^(k−1) binom(n−1,k−1) and first correction −μ R_n'(1)2^(k−1) binom(n−2,k−2); all higher Taylor terms are O_k(μ n^(k−3)) by the compact-uniform derivative bound (absent for k=2). Divide by H and use R'_n(1)/R_n(1)→2. In the alternative normalization (2n)^(k−1)/(k−1)!, the relative correction is −(k−1)(k/2+2)/n+o(1/n).

The essential distinction is between real leading-order approximation and a complex local bound sufficient to differentiate. A formal differentiation of an o(1) error would not justify this result. Finite prime orders, arbitrary score fibers, and unrestricted path-count conjectures remain open.
