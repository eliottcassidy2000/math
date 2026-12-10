# Erdős #25: worst-phase criterion and finite-block refutations

**PROVED:** Exact worst-phase and Baire-category reductions for the activated sieve, and a sufficient finite-block criterion for refutation. **OPEN:** Whether the harmonic maximum obeys the required bound. The natural-density example below is not a harmonic counterexample.

## Setup and claim

Fix distinct positive moduli $m_i$ and residues $a_i$, with the inclusive activation convention of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). On $G=\widehat{\mathbb Z}$, put $U=\bigcup_i(a_i+m_iG)$ and $b=\mu(U)$. For $x\in G$ define
$$
f_n(x)=\mathbf 1\{x+n\equiv a_i\pmod{m_i}\text{ for some }m_i\le n\}.
$$
Write $A_N(x)=S_N^{-1}\sum_{n\le N}w_n f_n(x)$, with positive nonincreasing weights $w_n$, $S_N=\sum_{n\le N}w_n\to\infty$. In particular $w_n=1$ gives natural averages; $w_n=1/n$ gives harmonic averages (the normalization $H_N$ is equivalent to $\log N$). Let
$$
M_N=\max_{x\in G} A_N(x),\qquad W=\limsup_N M_N.
$$
Then:

1. $A_N(x)\to b$ for Haar-almost every $x$.
2. For a residual set of $x$ the set of subsequential limits is exactly $[b,W]$. These conclusions hold simultaneously for any countable list of weight sequences, with each sequence's own $W$.
3. Convergence holds **at every phase** if and only if $M_N\to b$, in which case it is uniform. In particular the original log-density question, quantified over all residue families, is equivalent to the upper bound $\limsup_N M_N\le b$ for every family with harmonic weights. This equivalence does not assume in advance that an existing logarithmic density must equal Haar at each exceptional phase.

## Proof

A finite prefix $U_K$ gives a lower bound for $f_n$ once $n$ exceeds every prefix modulus. For a fixed period $q$ the sum of weights on any one congruence class differs from $S_N/q$ by $O_q(w_1)$: unweighted counting discrepancy is bounded, and summation by parts uses the monotonicity of the weights. Finite initial activation also costs only $O_K(1)/S_N$. Therefore $\liminf_N\inf_x A_N(x)\ge b$ by increasing $K$.

For the upper bound a.e., use $f_n(x)\le \mathbf 1_U(x+n)$. Rotation by $1$ on $G$ is ergodic: an invariant $L^2$ function has invariant conditional expectation on every finite cyclic quotient, hence that expectation is constant, and the finite quotients generate the sigma algebra. For this additive rotation (not the multiplicative action of units), the [pointwise ergodic theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC1076138/) now gives ordinary orbit averages tending to $b$ a.e. Decreasing-weight summation by parts transfers this to $A_N$'s upper bound. Explicitly, if $T_n/n\to b$, then
$$
\frac{w_N T_N+\sum_{n<N}(w_n-w_{n+1})T_n}{S_N}\longrightarrow b
$$
because the coefficients of $T_n/n$ are nonnegative, sum to one, and give every fixed initial segment mass tending to zero.

For the category upper endpoint, an old activated witness at time $n$ for phase $x$ is **still activated** at time $n+t$ for phase $x-t$ when $t\ge0$. The shift loses at most $S_t$ from the numerator, since $\sum_{n\le N}(w_n-w_{n+t})\le S_t$. Also $S_{N+t}\le S_N+S_t$, so
$$
A_{N+t}(x-t)\ge A_N(x)-2S_t/S_N .
$$
Here $S_0=0$. Each $A_N$ is locally constant, depending only on the finite activated conductor, so a maximizer exists. Given any cylinder $c+qG$, move an $N$-maximizer into it using a $t\in\{0,\ldots,q-1\}$. This costs $o(1)$ for fixed $q$, along any subsequence achieving $W$. Thus for each $\eta>0$, each union $\bigcup_{N\ge R}\{A_N>W-\eta\}$ is open dense. The corresponding unions $\bigcup_{N\ge R}\{A_N<b+\eta\}$ are also open dense, because the a.e. convergence set intersects every cylinder. Baire and the uniform lower bound give the endpoints on a residual set. Finally $|A_{N+1}-A_N|\le w_{N+1}/S_{N+1}\to0$, so no value between the endpoints can be skipped. If $W>b$, those phases have no density. Replacing every $a_i$ by $a_i-x\pmod{m_i}$ at any one such phase gives an ordinary instance of #25. If $W=b$, the uniform lower bound and $M_N$ give uniform convergence.

## Exact finite optimization

At a horizon $N$, make a vertex $(n,i)$ whenever $m_i\le n\le N$, with weight $w_n$. Connect distinct-time vertices $(n,i),(n',j)$ if
$$
a_i-n\equiv a_j-n'\pmod{\gcd(m_i,m_j)}.
$$
Then $S_N M_N$ is the maximum weight of a clique. The forward direction takes one witness per hit time, never counting two witnesses at that time. The reverse direction is the simultaneous generalized CRT: at each prime take the residue for a largest exponent in the clique, and the edges force all the lower exponent residues to agree. There is no analogous guarantee for a selection of good pairwise *counts* without consistent witness labels. A fixed cylinder $c+qG$ may be imposed by dropping vertices inconsistent with $x\equiv c\pmod q$. For the masked objective at phase zero after selecting a translation, only times outside the fixed mask earn weight; these can be enforced by deleting the other vertices. This is a finite certificate, not a bound on its value.

## A sufficient way to build a harmonic counterexample

Fix a finite prefix of genuine distinct-modulus rules and call its ambient union $B$ (allow $B=\varnothing$). Suppose some $c>0$ has the following property: for every $M$ and every $\epsilon>0$, there are a finite block $F$ of distinct moduli all $>M$, and a horizon $X$, such that, for its ambient union $U_F$,
$$
\mu(U_F\setminus B)<\epsilon,
\qquad
\frac1{H_X}\sum_{n\le X}\frac{\mathbf 1_{n\notin B}}n,
 \mathbf 1\{n\text{ hits an activated rule of }F\}\ge c.
$$
A phase found by the finite optimization can be installed by translating the new block's residues before testing these two inequalities. The mask itself is not moved. No mask is needed for the simplest use.

Choose the successive $\epsilon_j$ with $\sum_j\epsilon_j<c/4$. After choosing a block and its high horizon, wait until a later horizon where the harmonic average of the finite accumulated family is less than $\mu(B)+c/3$. This is possible since the eventual periodic family has Haar mass below $\mu(B)+c/4$. Then choose the next minimum modulus above this low horizon. Future blocks cannot change any low checkpoint. At the high checkpoints the fixed prefix contributes $\mu(B)+o(1)$, and the marked excess contributes at least $c$ outside it. The resulting increasing list has different lower and upper harmonic limits at phase zero, and hence refutes #25. This is a **sufficient** test. An arbitrary complement of an ever-growing prefix is not a fixed mask, so failure to find these blocks does not prove #25.

## Hostile calibration: the same test succeeds for natural averages

For any $\eta\in(0,1)$, take finite all-zero blocks with moduli in $[\lceil2^{-j}X_j\rceil,X_j]$, the successive lower endpoints strictly beyond all earlier upper endpoints. For fixed $j$ this interval is covered by finitely many dyadic divisor windows, each with Haar mass tending to zero as $X_j\to\infty$ by [Ford's divisor-in-an-interval estimates](https://annals.math.princeton.edu/2008/168-2/p01) (the Haar mass for a finite window is the ordinary density obtained by taking the counting horizon to infinity). Choose $X_j$ so the $j$-th mass is below $\eta 2^{-j}$. The full union has Haar mass $b<\eta$. At phase zero every $n$ in the marked interval hits its own modulus, including the endpoint, so $W_{\rm natural}=1$. Consequently almost every phase has natural density $b$, but a residual set has **every** subsequential natural density in $[b,1]$. The displayed witness interval itself contributes only $O(j)/H_{X_j}$ harmonically, which can be made arbitrarily small; this does not bound the block's other harmonic hits.

**Next exact target:** either find the small-Haar/high-harmonic finite blocks above, or bound the weighted CRT clique using information beyond pairwise moduli overlap. The harmonic criterion does not follow from the a.e. theorem, and the all-zero natural example rules out transplanting a natural-count maximum bound.
