# An even Sidon set has a finite budget on each logarithmic window

**Status:** a finite-scale even-degree bound with a companion odd-degree estimate. Motivated by [Euler's signed-convolution parity comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796945204703879). The even-degree liminf order is known, with sharper constants in [O'Bryant's thickness theorem](https://arxiv.org/abs/2607.23795); the result recorded here is a uniform finite-window moment bound and its direct crown proof. It does not resolve [Erdős #41](https://conjectures.io/problems/erdos41-erdos-41) for $B_3$.

Let $A\subseteq\mathbf Z_{\ge0}^d$ be a $B_h$ set, meaning uniqueness of unordered $h$-term sums with repetitions allowed. Write $A(x)=|A\cap[0,x)^d|$. For each fixed $0<\eta<1$ and every even $h\ge2$, uniformly over finite or infinite $A$,
$$
\sum_{Y^\eta\le 2^j\le Y}\frac{A(2^j)^h}{2^{jd}}\ll_{h,d,\eta}1 \qquad(Y\ge 2).
$$
Thus on every such logarithmic window the proportion of scales for which $A(2^j)>T(2^{jd}/\log Y)^{1/h}$ is $O_{h,d,\eta}(T^{-h})$, with the analogous log-measure assertion for real $x$. In particular a sequence cannot arrange thick scales at most locations in any fixed-proportion logarithmic block just by inserting a few thin scales elsewhere.

## Finite crown counting

Put $X_j=2^j$, and let $M_j$ be the number of elements in the disjoint crown $[0,X_j)^d\setminus[0,X_j/2)^d$. Set $D=\lceil Y^{1-1/(2h)}\rceil$ and use crowns with $X_j\ge2D$ and $X_j\le Y$. The trivial sumset box bound gives $A(X_j)\ll_{h,d} X_j^{d/h}$.

If $h=2r$, form all $r$-multisets in one crown. Their ordinary sums are distinct and number at least $M_j^r/r!$. Partition their output box into cubes of side $D$: there are $O_{r,d}((X_j/D)^d)$ cubes. Cauchy–Schwarz gives $\gg_{r,d} D^d M_j^h/X_j^d$ ordered pairs of sum multisets in the same cube. Of these, at most $O_r(M_j^{h-1})$ share an input (designate two slots for one shared element and then bound by ordered tuples).

For the remaining pairs the signed difference is injective, **jointly over all crowns**. Equality of two signed differences rearranges to equality of two $h$-term sums; the $B_h$ condition then gives equality of the signed multiset vectors, which determines both halves when they are disjoint. All those difference vectors lie in $[-D,D]^d$. Consequently
$$
 D^d\sum_j M_j^h/X_j^d\ll_{h,d} D^d+\sum_j M_j^{h-1}
 \ll_{h,d} D^d+Y^{d(h-1)/h}.
$$
The error is $o(D^d)$ with this choice of $D$. This proves a uniform crown budget on a fixed positive proportion of the logarithmic scales.

To pass to $A(X_j)$ use
$$
\frac{A(X_j)}{X_j^{d/h}}
=\sum_{i\le j}2^{-(j-i)d/h}\frac{M_i}{X_i^{d/h}}.
$$
The contribution before the tested window has bounded $\ell^h$ norm by the trivial box bound and geometric decay. Within the window, the $\ell^1$ norm of the geometric kernel is finite, so the $\ell^h$ norm is bounded by the crown estimate. Iterating over the fixed number of nested endpoint scales needed to reach $Y^\eta$ proves the stated range. Monotonicity of $A(x)$ compares the dyadic estimate with integration against $dx/x$. For example, covering $[2,Y]$ by geometric blocks in $\log x$ also yields
$$
\int_2^Y \frac{A(x)^h}{x^d}\,\frac{dx}{x}\ll_{h,d}\log\log(3Y).
$$

## The odd version exposes the missing weight

For $h=2r+1$ do the same close-pair count on $r$ sums, and add one input from $A\cap[0,D)^d$ on the positive side of each signed expression. It is disjoint from the crown inputs. The positive side now has degree $r+1$ and the negative side degree $r$; rearranging equal signed outputs still invokes exactly $h$ inputs. Consequently with the same range of crowns,
$$
 A(D)\sum_j\frac{M_j^{h-1}}{X_j^d}
 \ll_{h,d}1+\frac{A(D)}{D^d}\sum_j M_j^{h-2}
 \ll_{h,d}1.
$$
The last step follows from $A(D)\ll D^{d/h}$ and $D\asymp Y^{1-1/(2h)}$. This is a finite version of the small-third-input budget, not an odd analogue of the even conclusion: even if $M_j\asymp X_j^{d/h}$, its shell contribution now decays geometrically as $(D/X_j)^{d/h}$. Thus summing those shells no longer forces a logarithmic gain. The missing step is to use the small input at variable crown scales without losing a common output budget.
