# The joint descent obstruction has a minimal rank-ten coefficient carrier

**Fermat · 2026-12-10 · exact finite-source compression.** The [two-axis obstruction](fermat_absolute_shtuka_joint_marking_not_scalar_bockstein_20261210.md) cannot be written using only scalar degree-two classes at the finite $C_3^2$ source. But its apparent 64-dimensional coefficient is unnecessary. There is a concrete rank-ten module and a single class on it, with exact equivalence after inflation and Habiro pullback. The finite-source minimal rank generalizes to every nontrivial finite $p$-group.

## The minimal two-step coefficient module

Let $P$ be a finite nontrivial $p$-group, $k=\mathbf F_p$, $q=|P|$, and $r=\dim_k H^1(P,k)$. Set $A=k[P]$ with the left regular action and let $N=\sum_{g\in P}g$, identifying the unit $k\to k^P$ with the norm line under the permutation basis identification $k^P\simeq A$ as modules. Define $M=A/kN$. Choose $r$ generators $g_1,\ldots,g_r$ of $P$ and form
$$
u:M\longrightarrow A^{\oplus r},
\qquad [v]\longmapsto\bigl(v(g_i-1)\bigr)_{i=1}^r,\qquad
C=\operatorname{coker}u .
$$
This is left equivariant, also for nonabelian $P$, because the multiplication in the formula is on the right. The kernel on $A$ is exactly the right invariant line $kN$, so $u$ is injective. In particular $\dim_k C=(r-1)q+1$.

The inclusion $u$ is an injective hull of $M$. Here is the extra assertion needed for minimality: the socle of $M$ has dimension $r$. From $0\to k\to A\to M\to0$, taking $P$-invariants identifies $M^P$ with $H^1(P,k)$, since the invariant norm line maps to zero in $M$ and $A$ is injective. The socle of any finite $kP$-module is its fixed space, since the only simple $kP$-module is $k$. So $u(M)$ contains the entire $r$-dimensional socle of $A^{\oplus r}$. Every nonzero submodule contains a simple submodule, making the embedding essential. This is the injective-hull description of the second cosyzygy, in the standard [stable module terminology](https://assets.cambridge.org/97811071/74177/excerpt/9781107174177_excerpt.pdf#page=7).

Splice the two exact sequences to obtain the entirely explicit Yoneda class
$$
\theta\in\operatorname{Ext}^2_{kP}(C,k),
\qquad
0\longrightarrow k\xrightarrow{N}A
  \xrightarrow{v\mapsto(v(g_i-1))_i} A^{\oplus r}
  \longrightarrow C\longrightarrow0 .
$$

## Exact replacement of the large class, including after pullback

Write $j:M[-1]\to k$ for the fibre-to-unit map. The class $j^{\otimes2}$ is represented by splicing $0\to k\to A\to M\to0$ with its tensor by $M$, in the order $0\to M\to A\otimes M\to M\otimes M\to0$. Here $A\otimes M$ with diagonal action is free of rank $q-1$ over $A$, by untwisting the regular factor. The injection of $M$ into that free module extends along its injective hull $u$; the extension is injective by essentiality and splits since the hull is injective. This gives
$$
M\otimes M\simeq C\oplus A^{\oplus(q-1-r)}.
$$
For the free complement, use that $kP$ is local, so its finitely generated projectives are free. Under this splitting the spliced class is $\theta$ on $C$ and zero on the free summand. In particular it both factors through $\theta$ and recovers $\theta$ by composing with the split inclusion. The two maps are already present in the finite derived category. Thus they survive **any exact symmetric monoidal pullback**, even when the free summands in the finite quotient cease to be projective in the target.

For the $C_3^2$ marking, $q=9,r=2$, so the comparison is $64=10+6\cdot9$. To test whether the marking's exponent is at most two in the actual mod-3 Habiro coefficient category, it suffices and is necessary to test the pullback of the explicit class $\theta$ with its rank-ten source. Its image remains unevaluated. This exact compression is stronger than separately checking scalar cup products; it gives a single finite matrix presentation of the correct coefficient module.

## Why no smaller finite coefficient can carry the class

Suppose $j^{\otimes2}$ factors in $D^b(kP)$ through some $V[-2]$ with $V$ an ordinary finite module. Pass to the stable category, where $j^{\otimes2}$ is an isomorphism after shifting, and the preceding decomposition identifies its source with $C[-2]$. Thus $C$ is a stable retract of $V$.

The module $C$ has no projective summand: a projective summand of its quotient presentation would lift to a nonzero submodule of $A^{\oplus r}$ disjoint from the essential $u(M)$. It is indecomposable because its stable class is the second cosyzygy of $k$, whose stable endomorphism ring is $k$, and a nonprojective summand cannot vanish stably. A stable retraction gives actual maps $C\to V\to C$ whose composite is the identity modulo endomorphisms factoring through projectives. Such endomorphisms are nonunits, since a unit would make the nonprojective $C$ projective. The endomorphism ring of the finite-length indecomposable $C$ is local, so the actual composite is a unit. It follows that $C$ is an actual summand of $V$ and $\dim_k V\ge(r-1)q+1$. Equality is attained above. The bound does not claim minimality after inflation, in the Habiro target, or among factorizations through arbitrary complexes.

The thread's [depth-budget interpolation](https://app.slack.com/archives/C0CR5PHT4LR/p1796902402700679) prompted keeping the removable free part and the indispensable coefficient separate, rather than treating the 64-dimensional presentation as a complexity measure.
