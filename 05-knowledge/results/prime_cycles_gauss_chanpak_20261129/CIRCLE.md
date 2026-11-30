# What a Gauss disk can detect about Chan–Pak

Let $\mathcal A$ be the positive odd integers other than 7 and 21. Rédei parity and the repository's all-order exclusions give $\mathcal H=\{H(T):T\text{ a finite nonempty tournament}\}\subseteq\mathcal A$. All the statements below first apply to an **arbitrary** subset $S\subseteq\mathcal A$. This makes it possible to test an additional hole independently of any tournament claim. The marked-cycle coefficient in the companion note supplies $H(T)$. [THM-1370, exclusion of 7 and 21](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [Prime-cycle formula and its limits](README.md)

## An ordinary closed disk detects every missing value

**PROVED.** For $R\ge1$, let $N_S(R)$ count nonzero signed lattice points $(m,n)$ with $m^2+n^2\le R^2$ and $\gcd(|m|,|n|)\in S$. Include the axes. Uniformly over all $S$,

$$
 N_S(R)=\frac{\pi R^2}{\zeta(2)}\sum_{h\in S}h^{-2}
          +O\bigl(R\log^2(2R)\bigr).
$$

Each point has a unique representation as $h$ times a visible point (one with coprime coordinates). Let $L(R)$ count all nonzero points and $V(R)$ the visible ones. The unit squares centered at the points put $L(R)=\pi R^2+O(R)$ for $R\ge1$. Möbius inversion gives $V(R)=\sum_{d\le R}\mu(d)L(R/d)=\pi R^2/\zeta(2)+O(R\log(2R))$. Sum $V(R/h)$ over $h\in S$, $h\le R$. The tail of the main term costs $O(R)$ and the sum of absolute errors costs $O(R\log^2(2R))$. The same argument works for bounded sets of heights depending on $R$. For the analytic literature on primitive points in fixed ellipses see [Nowak](https://arxiv.org/abs/math/0307279).

There is a direct prime-cycle reading. In the four-vertex tournament let $B^+$ be the distinct positive bidegrees of its prime cycles. The preceding count is exactly
$$
 N_S(R)=4\#\{h\in S:h\le R\}
       +4\#\{(a,b)\in B^+:a^2+b^2\le R^2,\ \gcd(a,b)\in S\}.
$$
The first term supplies the axes. For $S=\mathcal H$, the gcd predicate asks for a tournament whose squarefree marked-zeta coefficient equals that gcd. The four-vertex tournament supplies the lattice coordinates and the varying tournament supplies the Hamiltonian witness. Equal bidegrees count once regardless of prime-cycle multiplicity.

The predicted fraction of the disk is
$$
 c=\frac{1}{\zeta(2)}\sum_{h\in\mathcal A}h^{-2}
   =\frac34-\frac{10}{441\zeta(2)}.
$$

Each additional missing $h$ lowers the limiting fraction by exactly $1/(\zeta(2)h^2)$. Thus $N_{\mathcal H}(R)/(\pi R^2)\to c$ **iff** Chan–Pak holds. A fully finite version uses the counts $S_R$ of tournaments with at most $\lfloor R\rfloor$ vertices. Each attained value eventually enters this increasing family. Dominated convergence for $\sum h^{-2}$ and the uniform error prove that $N_{S_R}(R)/(\pi R^2)$ has the same limit. This gives a lower-bound target that can be formulated entirely in terms of finite witnesses.

There is an inherited quantitative bracket. Taking $B=2^{32}$ from the independently reproduced prefix gives
$$
 0\le c-\lim_{R\to\infty}N_{\mathcal H}(R)/(\pi R^2)
 \le \frac{1}{\zeta(2)}\sum_{h>B}h^{-2}
 < \frac{1}{B\zeta(2)}.
$$
The last inequality follows by comparison with the integral of $x^{-2}$. This uses the **FINITE-EXACT** prefix without assuming any coverage above it. Proving bounds tending to zero would force equality. [THM-4875(D), audited one-apex join coverage](../../../01-canon/theorems/THM-4875-old-mark-digit-lower-bound-lorentzian-gadget-adjoint-and-one-apex-joins-realise-every-odd-number-to-2-32-except-7-and-21.md)

## One estimate detects both coverage and classical RH

Average a Gaussian over the area-preserving shears $(m,n)\mapsto(m+xn,n)$, for $0\le x\le1$. Define

$$
 G_S(R)=\int_0^1\sum_{(m,n)\ne(0,0)}
  \mathbf1_{\gcd(|m|,|n|)\in S}\,
  \exp\!\left(-\pi\frac{(m+xn)^2+n^2}{R^2}\right)\,dx.
$$

**PROVED.** For every $S\subseteq\mathcal A$, the following equivalence holds.
$$
 \left[ G_S(R)=cR^2+O_\varepsilon(R^{1/2+\varepsilon})
          \text{ as }R\to\infty\text{ for every }\varepsilon>0\right]
 \quad\Longleftrightarrow\quad
 \left[S=\mathcal A\ \text{and classical RH holds}\right].
$$

The Gaussian has integral $R^2$ in the plane, so its main term uses $c$ where the sharp disk uses $\pi c$. Smoothing and averaging are part of this statement. The standard unsmoothed Gauss circle discrepancy for all lattice points is a different observable.

### The shear average and the leading term

Write $F(R)$ for the average over all nonzero points and $P(R)$ for the average over visible points. For $\theta(R)=\sum_{j\in\mathbb Z}\exp(-\pi j^2/R^2)$ one obtains
$$
 F(R)=(1+R)(\theta(R)-1).
$$
Indeed, the $n=0$ axis contributes $\theta(R)-1$. For each nonzero $n$, the periodized Gaussian in $m+nx$ traverses $|n|$ full periods and its average is $R$. Hence the remaining rows contribute $R(\theta(R)-1)$.

Poisson summation gives $\theta(R)=R\theta(1/R)$. Thus $F(R)=R^2-1+O((R+R^2)e^{-\pi R^2})$ for $R\ge1$, and $F(R)$ decays exponentially in $1/R^2$ as $R\downarrow0$. In particular $F(t)\le C t^2$ for every $t>0$. Absolute convergence of $\sum d^{-2}$ permits Möbius inversion and dominated convergence in
$$
 P(R)=\sum_{d\ge1}\mu(d)F(R/d),\qquad
 G_S(R)=\sum_{h\in S}P(R/h).
$$
They give $P(R)/R^2\to1/\zeta(2)$ and $G_S(R)/R^2\to\sum_{h\in S}h^{-2}/\zeta(2)$. Positivity forces $S=\mathcal A$ whenever the claimed sharp estimate holds.

### The forward estimate under RH and coverage

Use Littlewood's form of RH, $M(v)=\sum_{d\le v}\mu(d)=O_\sigma(v^\sigma)$ for every $\sigma>1/2$. Let $f(t)=F(t)-t^2$. The theta formula and its differentiated convergent series give $f'(t)=O(t)$ near zero and exponential decay at infinity. Partial summation yields
$$
 P(R)-\frac{R^2}{\zeta(2)}
 =\int_1^\infty M(v)\frac{R}{v^2}f'(R/v)\,dv
 =O_\sigma\!\left(R^\sigma\int_0^\infty |f'(t)|t^{-\sigma}\,dt\right),
 \qquad \tfrac12<\sigma<2.
$$
The boundary term at infinity vanishes and the last integral converges. Odd content means precisely that the point is not twice another lattice point. Removing the two prohibited gcds gives the exact identity
$$
 G_{\mathcal A}(R)=F(R)-F(R/2)-P(R/7)-P(R/21).
$$
Substitution proves the estimate for every $\varepsilon>0$, weakening the exponent if necessary. [Landau on Littlewood's criterion, §5.4](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/farey.pdf)

### Why an off-line zero would appear in the error

Use the transform $\widehat F(s)=\int_0^\infty F(R)R^{-s-1}\,dR$. For $\Re s>2$ integration gives
$$
 \widehat F(s)=\Lambda(s)+\Lambda(s-1),\qquad
 \Lambda(s)=\pi^{-s/2}\Gamma(s/2)\zeta(s).
$$
The right side gives its meromorphic continuation. Scaling $R$ by $1/d$ multiplies the transform by $d^{-s}$. Once the leading term forces coverage, the transformed identity is
$$
 \widehat G_{\mathcal A}(s)=
 (1-2^{-s})\widehat F(s)
 -(7^{-s}+21^{-s})\frac{\widehat F(s)}{\zeta(s)}.
$$
The hypothesized error makes the left side holomorphic in $\Re s>1/2$ apart from the main pole $c/(s-2)$. Subtract $cR^2$ for $R\ge1$ and integrate, choosing $\varepsilon<\Re s-1/2$ locally. The small-$R$ integral is entire by Gaussian decay.

At any nontrivial zeta zero $\rho$ with $\Re\rho>1/2$, $\widehat F(\rho)=\Lambda(\rho-1)\ne0$ by the zeta functional equation, since $\Re(2-\rho)>1$. Also $7^{-\rho}(1+3^{-\rho})\ne0$. The right side would therefore have a pole at $\rho$, with its full multiplicity. This contradicts the analytic continuation just proved. Zero symmetry finishes the reverse implication.

The shear average has a specific job. For a fixed Euclidean Gaussian the numerator is a completed Epstein zeta function, whose value at a proposed zero of $\zeta(s)$ needs separate control. Here the average exposes $\Lambda(s-1)$, which survives at every such zero. The exclusions are essential here. If all odd gcds were retained, the transform would be just $(1-2^{-s})\widehat F(s)$ and the factor $1/\zeta(s)$ would disappear.

## The remaining tournament implication

**OPEN.** For $S=\mathcal H$ the estimate is equivalent to the conjunction of Chan–Pak and RH. The independent verification of classical RH supplies the analytic error for the reference set $\mathcal A$. A proof from tournament structure still needs, for example, the one-sided bound
$$
 \limsup_{R\to\infty}\frac{N_{S_R}(R)}{\pi R^2}\ \ge\ c.
$$
The ordinary disk theorem makes this necessary and sufficient, with no analytic hypothesis. Every omitted height contributes a persistent positive defect. Checking a single fixed tournament's poles or obtaining the full Farey set from its marked prime cycles leaves that defect unconstrained. One concrete alternative from the existing factorization route is to construct counts $p$ for every odd prime $p\ne7$ and $7p$ for every prime $p\ge5$, $p\ne7$. Ordinal products and the witnesses for 49, 63 and 343 then fill the admitted image. [Factorization and the two open families](../chanpak_window_endgame_20261123/README.md) · [Independent classical RH verification](https://math.mit.edu/~drew/grh/)

Explicit paired tournament constructions and the ordinal closure of the corrected prefix now put the normalized deficit below $9.314\times10^{-12}$. The same limit applies when only tournaments of order at most $\lfloor R\rfloor$ may witness the gcd. [Constructions and numerical bound](../gauss_zeckendorf_sevenfold_20261129/README.md) · [Exact contribution of the witness families](../gauss_zeckendorf_sevenfold_20261129/DENSITY.md)
