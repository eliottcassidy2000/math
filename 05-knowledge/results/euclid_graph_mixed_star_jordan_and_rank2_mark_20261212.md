# Mixed stars read the Jordan shape; growth reads the mark separately

Use the [two-star Schur identity](https://github.com/eliottcassidy2000/math/commit/6abd2c2099e7216b17d00325d15fa66535d82e23). The observed pair of individual one-star spectra and the final two-star spectrum (with the new edge color known) recovers the mixed series $x^\top(tI-B)^{-1}y$. Here $x,y$ are independent uniform old-label columns.

## A Fourier readout of the rational canonical data

Let $\psi$ be a nontrivial additive character of the palette field. For any polynomial $h$, with $H=h(B)$,
$$\mathbb E\psi(x^\top H y)=q^{-\operatorname{rank}H}.$$
Condition on $x$ and average in $y$: the inner average is the indicator of $H^\top x=0$. Thus the law of the mixed Laurent series reveals $\operatorname{rank}f(B)^j$ at all monic irreducibles $f$ and powers $j$. Differences of successive nullities, divided by $\deg f$, count primary chains of length at least $j$. Conversely conjugacy gives the same entire mixed-series law, since independent uniform input and covector may be transformed by any similarity. So the mixed series law, without the individual one-star marks, is exactly a dictionary for the full rational Jordan shape.

For the joint law put $a=F(B)c$, $b=G(B)c$. Still conditioning on $y$ gives
$$\mathbb E\psi(x^\top H y+x^\top a+y^\top b)
=q^{-\operatorname{rank}H}\,\mathbf1_{\{a,b\in\operatorname{im}H\}}\,\psi(z^\top b),\qquad Hz=a.$$
Interpret the right-hand side as zero when the image condition fails. Averaging uses the affine coset of $\ker H$ (signs are immaterial in characteristic two). The phase is independent of the lift since $H$ is symmetric. This directly reads the marked image filtration, not just the annihilator of $c$.

## A classified boundary case, not just an example

Over $\mathbb F_2$ take rank-two nilpotent $B$ of index three on $n\ge4$ labels. The entire current rational shape is $(3,1^{n-3})$, $P=t^{\lfloor n/2\rfloor}$ and the all-ones annihilator is $t^2$. Put $w=Bc$. Symmetric rank one and the diagonal identity imply $B^2=ww^\top$; in particular $w\ne0$ and $Bw=0$. In the two-star quotient by $t^{\lfloor n/2\rfloor-2}$ the $t^{-3}$ terms cancel. The trimmed cubic's constant coefficient is
$$x^\top K y,\qquad K=B+cw^\top+wc^\top.$$
If $c\in\operatorname{im}B$, then $c,w$ are independent, span the image, and the only rank-two alternating matrix on that image (over $\mathbb F_2$) is $cw^\top+wc^\top$. Thus $K=0$. Conversely $K=0$ implies $c\in\operatorname{im}B$. Otherwise $K$ is a nonzero alternating matrix with image dimension at most three, so its rank is two. The constant coefficient is then 1 with probability $3/8$. Given both spokes and a nonzero constant, the new connecting edge toggles the quadratic coefficient, of which exactly one choice gives an irreducible cubic. Thus the conditional irreducible probability is **0 if $c\in\operatorname{im}B$, and $3/16$ otherwise**.

Literally at order five the two-edge star plus two isolates and the spanning four-edge star have the same full rational shape and mark annihilator. Their two-step irreducible counts are **384 versus 0** out of 2048 each. The marked Fourier test $\psi(x^\top By+x^\top c)$ has expectations 0 and $1/4$ respectively. At every odd $n\ge5$ the spanning star and a two-leaf star padded by isolates give the same obstruction.

## Exact weight of this mark

Write $B=uv^\top+vu^\top$ with $u,v$ independent. The four vertex types $(u_i,v_i)$ give an isolated type 00, and a complete tripartite graph on the nonzero types. If their counts are $A,B',C$, the restriction to the image has trace zero, determinant $AB'+AC+B'C$ mod two, and is nonzero exactly when at least one of these counts is odd. Thus index three occurs exactly when one nonzero-type count is odd; at least two distinct nonzero types must occur to have rank two. Each graph has six ordered bases for the image, giving six assignments of types.

For a specified odd nonzero type, the four-type parity count is $(2\cdot4^n+4\cdot2^n)/16$ at odd $n$ and $2\cdot4^n/16$ at even $n$, by the four-coordinate parity filter. Subtract $2^{n-1}$ words with only that nonzero type, multiply by three and divide by six. The labeled totals are $2^{2n-4}-2^{n-3}$ for odd $n$, and $2^{2n-4}-2^{n-2}$ for even $n$. The mark is in the image exactly when there are no isolates and exactly two nonzero types; the mark condition requires a linear functional taking value one on all occupied types. At odd $n$ these are all spanning complete bipartite graphs, giving $2^{n-1}-1$; at even $n$ the index-three parity condition rules them out. Therefore the exceptional fraction is exactly $2^{-(n-3)}$ at odd $n$, and zero at even $n$ (when the class is nonempty). Literal counts through order six are $3,12,60,240$, with exception counts $3,0,15,0$.

## Actual nested growth also retains hidden history

At order five condition on this same observed full shape and annihilator. An order-four observation $P=t^2+t, M=t+1$ identifies a three-leaf star: all degrees are odd, and edge parity is odd. If it extends to an order-five graph in our conditioned class, the tripartite description forces a spanning $K_{1,4}$ or $K_{2,3}$ (a new isolated vertex or a third nonzero part does not have index three). Thus the two-step event is impossible. On the other hand the order-four mark $M=t^2+t$ with that same order-four polynomial excludes both spanning bipartite cases: their deletions are empty, three-leaf stars, or four-cycles. This history has positive probability, for example a single old edge followed by the second edge of a two-leaf star. It gives the two-step event with probability $3/16$. Hence even adding the entire rational shape to the current marked-polynomial observation does not make the actual nested process Markov.
