# Where the five in the binary affine group is spent

**PROVED** below for all dimensions. We use Definition 6.1 on pp. 13–14 of the supplied *Graph Isomorphism in Time n^{O(log n)}* (Claude, December 2026). The proofs need neither the manuscript's complexity claims nor classification of finite simple groups. The arithmetic input is **CITED** [Quillen's computation, stated by Mitchell on p. 1](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/Mitchell-finitefieldsKtheory.pdf#page=1).

## A sharp count

An $A_5$-chain in a finite group $G$ consists of
$G\ge H_1\ge N_1\ge H_2\ge N_2\ge\cdots$, with $N_i\triangleleft H_i$
and $H_i/N_i\simeq A_5$. Write $\ell(G)$ for the maximum number of pairs.
For a permutation action at $p$, $\lambda(G,p)$ additionally requires at every step that
$N_i$ be transitive on $O_i=H_i p$ and that the pointwise kernel of $H_i$ on $O_i$ lie in $N_i$.
The orbit can shrink **between** steps. The first condition is $H_i=N_i(H_i)_p$, so restriction to stabilizers gives
$\lambda(G,p)\le\ell(G_p)$. Also $60^{\ell(G)}$ divides $|G|$ by multiplication of indices. A group of order 5 itself has $\ell=0$.

**Theorem 1.** Put $r=\lfloor d/4\rfloor$ and $c(0)=0$. For $d\ge1$ and any affine point $p$,

$$
\begin{aligned}
\lambda(\mathrm{AGL}_d(2),p)&=\ell(\mathrm{AGL}_d(2))=\ell(\mathrm{GL}_d(2))\\
&=\sum_{i=1}^d v_5(|K_{2i-1}(\mathbf F_2)|)
=r+v_5(r!)=\sum_{j\ge0}\left\lfloor\frac{d}{4\cdot5^j}\right\rfloor=:c(d).
\end{aligned}
$$

*Upper bound.* Choosing an ordered basis gives $|\mathrm{GL}_d(2)|=2^{\binom d2}\prod_{i=1}^d(2^i-1)$. Translations only add powers of two. For $i\ge1$, Quillen gives $K_{2i-1}(\mathbf F_2)\simeq C_{2^i-1}$ and $K_{2i}=0$ over this field. The positive even restriction matters since $K_0=\mathbb Z$. The integer $2^i-1$ has a five exactly when $4\mid i$. In $16^u-1$, raising 16 to an exponent prime to 5 leaves one five and every subsequent fifth power adds one, by binomial expansion at 1. This gives $1+v_5(u)$ and the displayed sum.

*Attainment.* On four dimensions take five vectors $e_1,e_2,e_3,e_4,\sum e_i$. Their sole nonempty zero sum uses all five. Every permutation extends linearly and faithfully. Use $r$ independent frames and leave $d-4r$ coordinates alone. We can permute the frames too. Recursively embed $P_r\le S_r$ by grouping $r$ objects into $s=\lfloor r/5\rfloor$ sets of five with the others fixed, and taking
$P_r=A_5^s\rtimes P_s$ (trivial for $r<5$). For $A_5^r\rtimes P_r$ lift the chain from the quotient first, then delete one direct factor at a time. This yields $r+s+\lfloor s/5\rfloor+\cdots$ steps. Extend every group in that chain, including the final kernel, by the **same translations**. Every orbit is the full space and all actions on it are faithful. This proves both conditions for $\lambda$. $\square$

The manuscript's direct product example on $16^r$ points takes $r$ steps. Permuting frames wins the first additional step at $r=5$. We have $c(d)<5d/16$ for $d>0$, approaching equality in ratio along $d=4\cdot5^j$. Replacing 5 by any odd prime $p$ with $\operatorname{ord}_p(2)=p-1$ and $v_p(2^{p-1}-1)=1$ gives the analogous exact $A_p$-chain count. Use $p$ vectors with one relation in dimension $p-1$, $p$-sets of blocks and the same binomial argument. The two arithmetic hypotheses are used in the upper bound.

## Binary matrices and the loss at a root

**Theorem 2.** Take $G=\mathrm{GL}_a(2)\times\mathrm{GL}_b(2)$ acting by $X\mapsto LXR^{-1}$ on $a$ by $b$ binary matrices. Here $a,b\ge1$. At any matrix of rank $k$,

$$
\lambda(G,X)=
\begin{cases}
0 & k=0,\\
c(k)+c(a-k)+c(b-k)&1\le k\le\min(a,b).
\end{cases}
\qquad \ell(G)=c(a)+c(b).
$$

These are independent linear changes of bases. Simultaneous permutation of names in a graph is a different action.

*Proof.* Zero has a singleton orbit, so the second condition forbids a step. Otherwise take $X_0=\mathrm{diag}(I_k,0)$ in rectangular blocks. The equation $LX_0=X_0R$ forces equal top-left blocks, zero lower-left in $L$ and zero upper-right in $R$. The two remaining off-diagonal blocks are free. The stabilizer thus has 5-valuation $c(k)+c(a-k)+c(b-k)$, an upper bound by restriction. Product chains and the order bound give the assertion about $\ell(G)$.

For equality **reverse the triangular choices**. Use the subgroup $H$ of lower block triangular $L$ and upper block triangular $R$. Its orbit of $X_0$ consists of the matrices

$$
\begin{pmatrix}M&MZ\\ YM&YMZ\end{pmatrix},
\qquad M\in\mathrm{GL}_k(2),\quad
Y\in\mathrm{Mat}_{a-k,k},\quad Z\in\mathrm{Mat}_{k,b-k}.
$$

Project $H$ onto the right top block and both bottom diagonal blocks. The kernel already acts transitively on this chart, using the left top block and both shears. The action on the chart is faithful. Indeed, invertible $M$ span all square matrices. Differences of $I$ and elementary transvections give off-diagonal units, and permuting rows gives all units (for $k=1$ take $I$). With $M=I$ the differences at $Y=0$ or $Z=0$ give the other two strips, and the four-term difference gives $YZ$ in the last corner, spanning that corner since $k>0$. An element fixing the whole span fixes every rank-one matrix, forcing $L=R=I$ in their respective dimensions over $\mathbf F_2$. Pull back the three chains from Theorem 1 through the projection. Each kernel remains transitive on this one faithful orbit. $\square$

| Square size | $\ell(G)$ | $\lambda$ by rank, starting at zero |
|---|---:|---|
| 4 | 2 | 0, 0, 0, 0, 1 |
| 5 | 2 | 0, 2, 0, 0, 1, 1 |
| 8 | 4 | 0, 2, 2, 2, 3, 1, 1, 1, 2 |

Rank one at size five retains two independent four-spaces. Full rank identifies the two actions through the diagonal stabilizer. Allow all matrix translations as well and the affine action has $\lambda=c(a)+c(b)$ everywhere, by the same transitive-kernel argument. In particular, root data can change this count even when the abstract group is fixed.

## A connected even graph spending every five

For a graph, the sign of an automorphism is $(-1)^f$ with $f$ the number of edges sent against arbitrarily fixed orientations. Changing one reference direction toggles the input and output comparisons, leaving this sign unchanged. Evenness means trivial sign on the **whole** automorphism group, in von Brömssen's sense used by [Royle, Praeger, Glasby, Freedman and Devillers](https://link.springer.com/article/10.1007/s10801-022-01197-0).

**Theorem 3.** Let $d=4r+b$, $0\le b<4$. On $\mathbf F_2^d$ join vertices whose XOR is one of the $5r$ frame vectors from Theorem 1 or one of the $b$ remaining basis vectors. This connected graph $X_d$ is even for every $d\ge3$ and has

$$
\mathrm{Aut}(X_d)=2^d\rtimes ((S_5\wr S_r)\times S_b),\qquad
\lambda(\mathrm{Aut}(X_d),x)=\ell(\mathrm{Aut}(X_d))=c(d).
$$

Here $2^d$ denotes the translation group. The local factor is the Clebsch graph of [THM-4624, §4](../01-canon/theorems/THM-4624-finite-beckman-quarles-for-unit-circle-cayley-graphs-affine-rigidity-except-clebsch-hamming-and-ternary-frame.md). One may take the frame to be the fifth roots of unity in $\mathbf F_{16}$. A primitive fifth root has degree four since 2 has order four modulo 5, and the five roots sum to zero.

*Proof.* The directions span. There is no dependence on at most four distinct directions, so any two different directions out of a vertex complete a unique square. Opposite edges of these squares propagate each direction throughout the graph, since one can move its edge by every other generator. Thus every automorphism permutes directions globally. After fixing zero it is linear by adding along paths. The minimal dependent sets are precisely the five-frames. All their permutations and all permutations of the remaining free directions extend, proving the group formula. This group is sandwiched between the attaining subgroup and the affine group in Theorem 1.

For **any** binary Cayley graph orient each matching of direction $s$ from vertices with $l_s(x)=0$ to those with $l_s(x)=1$, for a linear functional satisfying $l_s(s)=1$. For an affine automorphism $x\mapsto Lx+t$ the reversal bit
$l_s(x)+l_{Ls}(Lx+t)$ descends to an affine function on $\mathbf F_2^d/\langle s\rangle$. Its weight is $0,2^{d-2}$ or $2^{d-1}$ for $d\ge2$, always even for $d\ge3$. We proved above that this covers every automorphism of $X_d$. At $d=2$ interchanging the two bits and then translating by one basis vector gives a quarter rotation of the square, with positive edge sign. In fact the square is even by the same matching argument on the translation and coordinate-swap generators with the coordinate orientations. The general affine assertion can fail in dimension two on the complete graph. At $d=1$ the single edge is odd. $\square$

At $d=4$, the five neighbors $D$ of zero label the ten remaining vertices $Z$ by pairs. The $D\times Z$ array has one column per weight-two vector of length five, of binary rank four. Adjacency within $Z$ is disjointness of pairs, the [Petersen shell](clebsch_petersen_and_gewirtz_tutte_coxeter_shells_20261214.md). This is a second explicit example of the mechanism in Figure 2 and §12.2 of the manuscript. Its $5\times10$ incidence window determines the entire rooted graph by that disjointness rule. Unpinning the root gives the transitive kernel for one $A_5$ step. On the neighbors alone a point stabilizer has order 24, so that step is unavailable.

**Consequence for equinumerosity.** Every tournament has odd-order automorphism group since an involution interchanges the ends of some directed edge. Thus even its unrooted $\ell$ vanishes. For each $d\ge4$ the connected even graph above precludes a type bijection preserving $\ell$ at order $2^d$. This tests a different invariant from the Sylow refinement in [THM-4721](../01-canon/theorems/THM-4721-twisted-burnside-on-odd-fixed-point-sets-sylow-refinement-of-even-graphs-and-tournaments-components-walsh-basis.md).

## What the square adjacency matrix remembers

**Theorem 4.** Write $A$ for the adjacency matrix of $X_d$ over $\mathbf F_2$ and $B=A+((5r+b)\bmod 2)I$. Then

$$
B^2=0,\quad \dim(\ker B/\operatorname{im} B)=[b=0]4^r,\quad
\operatorname{rank}_2 B=(2^d-[b=0]4^r)/2.
$$

*Proof.* The commuting translation matrices square to the identity. On one frame $B$ consists of all translates of the Boolean function
$f(x)=1+\sum_{i<j} x_i x_j$ in four variables. Indeed the support has weights 0, 1, 4. The polar matrix is $J+I$, invertible since $J^2=0$. Hence the first differences span all linear parts, and a second difference gives the constant 1. The translates span precisely the affine functions plus $f$, of dimension six. The local homology dimension is $16-2\cdot6=4$. On a free bit the all-ones two by two differential has zero homology. The product graph makes $B$ the sum of these operators on their separate tensor factors. Split each local square-zero operator into zero lines and pairs $u\mapsto v\mapsto0$. A tensor summand containing any pair contracts by $v\mapsto u\mapsto0$ on that pair, since cross terms cancel in characteristic two. Only tensors of zero lines contribute. $\square$

| $d$ | $\lvert K_{2d-1}\rvert$ | $v_5$ of this order | $c(d)$ | degree of $X_d$ | binary rank of $A$ when degree even |
|---:|---:|---:|---:|---:|---:|
| 31 | 2,147,483,647 | 0 | 8 | 38 | $2^{30}$ |
| 32 | 4,294,967,295 | 1 | 9 | 40 | $2^{31}-2^{15}$ |

The $K$-groups supply exact integer valuations here. The binary homology is a separate construction. The graph at $d=32$ has $2^{32}$ vertices, one more than the order of $K_{63}$.

**FINITE-EXACT checks.** Run `python3 04-computation/experiments/quillen_five_frames.py` from the repository root. The [script](../04-computation/experiments/quillen_five_frames.py) checks the arithmetic through dimension 256, the rank tables, all chart spans up to three by three and the first two frames including intermediate dimensions. No enumeration in dimension 32 is required.

