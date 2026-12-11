# Which Collatz edit laws have atoms, and which finite-shell mixing rates persist?

Let $X$ have Haar law on $\mathbb Z_2$, $Q$ be the ordinary accelerated Collatz parity code, and $\mu_d$ the law of $Q(X)\oplus Q(X\oplus d)$ for **any** 2-adic mask $d$. At width $h$ this is the transition matrix $B_h$ of the resampled shell chain. Write $K(d,s)=\mu_d(\{s\})$ on positive finite masks. Five-bit rigidity identifies the complete atomic part of the kernel. Localizing the finite-shell chain near those atoms realizes $K$ as a strong limit of its highest-conductor blocks. The nonfinite starting masks give diffuse laws with very different mixing rates under Baire-generic and Haar-generic sampling. [Finite shell classes and the Haar limit](EDIT-SHELLS.md) · [Compact finite edit operator](EDIT-MASS.md)

## Five-bit rigidity and the complete atomic part

**FINITE-EXACT.** On 32 addresses consider $F_{i,b}(x)=Q_5(3^i x+b)$ with $i\bmod 8$ and $b\bmod32$. Given two slopes with exponent gap $j=i'-i\bmod8$, the following are the maxima, over all $i,b,b',D,S$, of the number of $x$ satisfying
$$
 F_{i,b}(x)\oplus F_{i',b'}(x\oplus D)=S .
$$

| $j$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Maximum out of 32 | 32 | 24 | 24 | 24 | 28 | 24 | 24 | 24 |

The 256 permutations form exactly 120 classes under input and output XOR translations, each with only one exponent modulo 8. The canonical representative is the lexicographic minimum of $(F(x\oplus D)\oplus F(D))_{x=0}^{31}$ over $D$. The replay computes the representatives and separately counts each translated comparison. [Finite replay](wavelet_sections.cpp)

**PROVED.** For all finite precisions, if $w$ is the number of ones of $s\bmod2^h$, then
$$
             B_h(d,s)\le(3/4)^{\max(0,w/10-2)}
$$
uniformly over $d$. In particular an infinite-support output mask is an atom of **no** forward edit law, regardless of the raw mask.

To see the obstruction, expose the raw bits from low to high. After $t$ bits, the two current arithmetic states are $3^m z+b$ and $3^{m'}(z\oplus D')+b'$, where $z$ is the remaining independent Haar raw input, $D'$ the remaining input mask, and $m,m'$ the observed odd counts. This follows by applying the affine branch formulas on the two fixed raw residues. Whenever the prescribed output prefix has an odd number of ones, either the comparison has already failed, or $m-m'$ is odd. In the latter case the probability of meeting the next five prescribed output bits is at most $24/32$, by the table. There are at least $w/2-5$ eligible start times just after an odd-indexed marked output bit with five bits still unread. Greedily take disjoint five-bit windows; each selected start removes at most five possible starts. Their locations depend only on the prescribed $s$, so conditional expectation multiplies the bounds. This gives the displayed inequality and rules out any fixed output with infinitely many ones by taking $h\to\infty$.

**PROVED.** If $d$ is nonfinite then $\mu_d$ has no atoms at all. Every nonfinite reverse edit also has atomless law. Indeed the only remaining case to exclude is an atom at a *finite* $s$ for a nonfinite $d$. By the Haar-preserving bijection $Q$, the atom probability is exactly the reverse atom probability of $d$ for the fixed $s$. In a reverse finite-prefix component the higher raw addresses have the form $z,Az+C$ after a change of Haar variable. The fixed-mask analysis shows that atoms occur only for an ordinary integral translation and have finite-support raw difference. The case $s=0$ forces $d=0$ by injectivity. With the qualitative finite forward coalescence theorem, all finite rows are purely atomic. Thus $K$ describes the *entire* nonzero atomic transition relation when both coordinates range over $\mathbb Z_2$. [Reverse carry and atom classification](INVERSE-DERIVATIVES.md) · [THM-4581, equal-time Haar coalescence](../../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md)

## The finite edit operator as a limit of high-frequency Haar blocks

**PROVED.** On $L^2(\mathbb Z_2)$ let $Bf(d)=\int f\,d\mu_d$ and let $P$ average each function on its invariant shell. For $h\ge2$ and $0\le d<2^h$ use the unit vectors
$$
 \psi_{d,h}=2^{h/2}\big(1_{d+2^{h+1}\mathbb Z_2}
                   -1_{d+2^h+2^{h+1}\mathbb Z_2}\big).
$$
They span the orthogonal complement of the width-$h$ space inside the width-$(h+1)$ space. The packet at $d=0$ is shell-invariant. For positive $d$ the packets have zero mean on every shell. In the positive packet basis the matrix of $B-P$ is
$$
 C_h(d,s)=B_{h+1}(d,s)-B_{h+1}(d,s+2^h).
$$
Pad this finite matrix with zeros on $\ell^2(\mathbb N_{>0})$. Then $C_h\to K$ and $C_h^*\to K^*$ **strongly**. The same statement holds for every fixed positive power.

Indeed toggling the top bit of the input mask toggles it in the output mask as well. This gives the block formula, also in the form $C_h(d,s)=B_{h+1}(d,s)-B_{h+1}(d+2^h,s)$. Each block is a contraction because it is the compression to an invariant packet space of a doubly stochastic operator. A fixed row consists of signed differences of daughter-cylinder masses for $\mu_d$. A finite set of its atoms carries all but arbitrarily small mass. Once their residues are distinct and all these atoms lie in the lower daughters, this row agrees in $\ell^1$ with the finite atomic approximation up to its tail mass. A fixed column is the same construction for the reverse law at $s$. Its atomic part gives the finite atoms in $K(\cdot,s)$; the diffuse part has maximum width-$h$ cylinder mass tending to zero, by compactness and atomlessness. The squared $\ell^2$ norm of its daughter differences is at most this maximum times its total mass. Hence both columns and rows converge in $\ell^2$. Density of finitely supported sequences and the contraction bound give both strong limits and allow taking any fixed power. In contrast, at packets centered on a fixed nonfinite mask the norm of the corresponding daughter-difference vector tends to zero in either direction by the complete atom classification.

An immediate spectral consequence is
$$
       \|(B-P)^n\|_{\mathrm{essential}}\ \ge\ \|K^n\|>0
               \qquad(n\ge1).
$$
A unit finitely supported vector embedded in the width-$h$ packet basis tends weakly to zero with $h$; different levels are orthogonal. Every compact operator sends these vectors to zero in norm while the image under $(B-P)^n$ tends in norm size to $\|K^n f\|$. The rows of every $K^n$ have sum one, giving strict positivity. In particular even the one-step essential norm is at least the $\ell^2$ norm of row 1, strictly greater than $1/\sqrt{12}$ by the two-flip theorem. None of these centered Haar powers is compact, although all converge strongly to zero as $n\to\infty$. Every positive singular value of $K$ is approached by singular values in the high-conductor blocks: $C_h^*C_h\to K^*K$ strongly, so testing a unit eigenvector of $K^*K$ gives a residual tending to zero for the finite positive matrices. This concerns singular values; the spectral radii of the nonnormal high blocks remain a separate question. [Positive collision mass above $1/12$](TWO-FLIPS.md)

**PROVED.** The limiting plane-energy slope bounds the entire atomic squared mass. Put $E_h=2^h p_h=\|B_h\|_{\rm F}^2$, where $p_h$ is the native probability that a uniform binary parallelogram survives at precision $h$. The Hilbert-space decomposition by resolution gives the exact identity
$$
      E_{h+1}-E_h=1+\|C_h\|_{\rm F}^2\quad(h\ge2).
$$
The inherited subspace contributes $E_h$ with the same orthonormal normalization; the packet at zero in the new block has value one and no cross terms. Strong convergence on every finite set of columns and monotonicity in the size of the column set imply
$$
  \liminf_{h\to\infty}(E_{h+1}-E_h)\ge 1+\|K\|_{\rm HS}^2
$$
in the extended nonnegative reals. The same lower bound holds for $\liminf E_h/h$ by summation. In particular if $K$ fails to be Hilbert–Schmidt then $E_h/h\to\infty$; the proposed finite limit $11/3$ would imply $\|K\|_{\rm HS}^2\le8/3$. This connects the two open problems without replacing the finite-energy count by a count of permanently surviving masks. [Forecast and native energy](RANDOM-TREE.md) · [Open Hilbert–Schmidt sum](EDIT-MASS.md)

## The entropy and total-variation barriers

Use base-two Shannon entropy and let $H_{h,n}(d)$ be the entropy of the width-$h$ row after $n$ resampled steps, for fixed starting mask $d$. At each fixed $h$ all nonzero shells mix to their uniform distributions.

**PROVED.** For every fixed nonzero finite mask and each fixed $n$, $H_{h,n}(d)/h\to0$ and the total variation distance to finite shell-uniform tends to one as $h\to\infty$. On a dense $G_\delta$ of **nonfinite** masks, for each $m$ there are arbitrarily fine precisions with $H_{h,m}(d)/h$ arbitrarily small. The same fine precisions work for all earlier steps. On these masks every positive-time law is singular continuous and gives full mass to a set of dyadic Hausdorff dimension zero. For every fixed time the finite TV distance tends to one as the precision tends to infinity. All the assertions can be restricted to any fixed nonzero shell.

In fact, the projection of the countable, finite-time edit law for a finite starting mask has entropy at most $1+\log_2 M+\eta h$ if $M$ of its atoms carry mass $1-\eta$. At fixed $m,h$ the entropy is constant on width-$h$ cylinders. The open sets $\bigcup_{h\ge N}\{d:H_{h,m}(d)/h<1/j\}$ are dense since they contain every finite mask. Take the countable intersection and remove the countable finite masks. Doubly stochastic evolution makes entropy nondecreasing in $m$. If row entropy is $o(h)$ the information random variable $-\log_2 p$ exceeds $o(h)$ with probability $o(1)$ after choosing a suitable threshold, by Markov. Thus $2^{o(h)}$ residues carry mass $1-o(1)$, while a fixed shell has size proportional to $2^h$. The TV distance between the consistent row and stationary marginals is nondecreasing under refinement, so convergence to one along a subsequence proves it for all large precisions. To see the stronger dimension conclusion choose $h_j\ge j^2$ with $H_{h_j,n}/h_j\le2^{-2j}$. With probability at least $1-2^{-j}$ the observed cylinder has mass at least $2^{-2^{-j}h_j}$, so at most $2^{2^{-j}h_j}$ such cylinders are needed. Borel–Cantelli puts almost every output in their limsup, whose Hausdorff dimension is zero by the cylinder covers and $h_j\ge j^2$. This proves singularity on each positive-measure shell. Atomlessness at each step follows by conditioning on the last starting mask; after one step the law of a nonfinite start gives the countable finite set zero probability.

**PROVED.** For Haar-almost every $d$ the opposite lower bound $\liminf_h H_{h,n}(d)/h\ge\delta$ holds simultaneously for all $n\ge1$ whenever the native plane-energy bound is $p_h\ll 2^{-\delta h}$. The 12-bit slope transfer certifies $\delta>0.570$. More strongly the lower local dimension of each such output law is at least $\delta$ at almost every output. For one step and the joint stationary pair $(d,S)$ the mean of the output's width-$h$ cylinder mass $B_h(d,S)$ is exactly $p_h$. At $n$ steps this mean is $2^{-h}\|B_h^n\|_{\rm F}^2\le p_h$ by contraction. For each $a<\delta$ the probability of a cylinder mass exceeding $2^{-ah}$ is summable in $h$. Borel–Cantelli, Fubini and then Fatou for the nonnegative information give the local dimension and entropy conclusions. Since a Haar-full set meets every nonempty open cylinder, the same finite-entropy open-set argument shows that $\limsup_h H_{h,n}(d)/h\ge\delta$ on a dense $G_\delta$, simultaneously with the zero lower rates above. Thus the Baire-generic entropy per observed bit oscillates despite atomless positive-time laws. [Mixed-section exponent](PARITY-ENERGY.md) · [Exact block certificates](SECTION-SEARCH.md)

## A finite mixing-time bound on the whole shell

**PROVED.** Write $N=2^h$ and let a nonsingleton shell contain $M$ masks. Set $\xi=4/N$. For every starting state its TV distance to shell-uniform after $n$ steps is at most
$$
    \frac{\sqrt{M-1}}2
       \exp\!\big(-n\,\xi(1-\xi)(1-\cos(\pi/M))\big).
$$
In particular time $O(NM^2(\log M+\log(1/\varepsilon)))$ suffices for distance $\varepsilon$. This bound holds without adding artificial holding steps.

First the multiplicative reversibilization $R_h=B_h^*B_h$ is connected on each original shell. Its positive edges join two outputs which occur in the same row. These output edges lift in either sheet to the next precision: choose a lift of the common input realizing the desired lift of the first output, then use the same input lift for some lift of the second output. Simultaneous top-bit translation handles either initial sheet. Thus if the two lifts of just one lower vertex are joined, the whole lifted shell is connected by lifting paths. The small base through $h=5$ is checked directly on all rows. For the valuation-$k$ shell ($k\ge1$) and for the odd $1\bmod4$ shell ($k=0$), use the row $d=2^k$. Whenever $h\ge k+2$, it has both outputs $d+2^h$ and $d$ modulo $2^{h+1}$ by the exact two-flip atom with separation $h-k$ and with a larger separation. At the first split $h=k+1$, $k\ge1$, choose the common raw low prefix zero or $2^{k-1}$: the respective slope and intercept after $k$ steps are $(1,0)$ or $(3,2)$, and $Q_2$ is the identity. The same row therefore supplies both unit outputs 1 and 3 above bit $k$. For the remaining odd shell use the row $d=3$. Raw inputs $4u,4u+3$ have low two-bit masks differing by 3 and arithmetic endpoints $u,9u+8$. At $h\ge5$, choosing $v_2(u+1)=h-5$ gives output $3+2^h$ modulo $2^{h+1}$, while the finite prefix of $u=-1$ gives output $3$. This joins the required lifts. [Two-flip atoms](TWO-FLIPS.md) · [Original irreducibility mechanisms](EDIT-SHELLS.md)

Every positive $B_h(d,s)$ on a nonsingleton shell is a multiple of $4/N$: the four inputs obtained by toggling $d$ and the top bit have the same derivative and are distinct. Each nontrivial cut $A$ of the output shell splits some row between its two sides, by the connectivity just proved. With $p_u=B_h(u,A)$ its *unnormalized* $R_h$ cut weight is $\sum_u p_u(1-p_u)\ge\xi(1-\xi)$. Sort any real test function increasingly. An edge's squared total increment dominates the sum of squared adjacent increments it crosses. Summing over edges and using the bound on every prefix cut shows that the Dirichlet form of $I-R_h$ dominates $\xi(1-\xi)$ times the usual path Laplacian form in this sorted order. The path on $M$ vertices has first nonzero Laplacian eigenvalue $2(1-\cos(\pi/M))$ (the cosine vectors at positions $i-1/2$ diagonalize it). Thus the squared centered singular norm of $B_h$ is at most $1-2\xi(1-\xi)(1-\cos(\pi/M))$. Apply this one-step contraction $n$ times and use Cauchy–Schwarz from a point mass to obtain the TV bound.

## Mixing a bounded number of bits above arbitrarily high valuations

**PROVED with FINITE-EXACT constants.** On the valuation-$k$ shell modulo $2^{k+t}$, there are $2^{t-1}$ unit labels, $d=2^ku$ with $u$ odd modulo $2^t$. In each of the following regimes every initial distribution has TV distance at most the stated factor to the $n$th power after $n$ steps. The centered $\ell^2$ operator norm satisfies the same bound.

| Relative width $t$ | Applies for | Minimum one-step entry | Contraction factor |
|---:|---:|---:|---:|
| 2 | $k\ge7$ | $176/512$ | $5/16$ |
| 3 | $k\ge7$ | $56/1024$ | $25/32$ |
| 4 | $k\ge6$ | $16/1024$ | $7/8$ |

Fix $L=7,7,6$ respectively. Condition on the common first $k-L$ raw bits of the addresses. Their remaining independent raw base is $z\bmod 2^{L+t}$ paired with $z\oplus2^Lu$, and the new parity outputs are the two values of the same $Q_{L+t}(Az+b)$ for $A$ a power of three and some $b$. The replay visits every such slope and offset, every odd $u$, and every output unit $v$. It uses one representative from each pair $z,z\oplus2^{L+t-1}$, which have identical derivative. The tabulated lower bounds before conditioning survive the average. For a doubly stochastic matrix on $q$ states with entries at least $a$, subtract $qa$ times the uniform kernel and divide by $1-qa$; the remainder is doubly stochastic and contractive. This proves the rates.

For two states the signed eigenvalue itself is explicit:
$$
 \lambda_k=2^{-k}\sum_{a<2^k}(-1)^{\mathrm{wt}(Q_k(a))+T^k(a)}.
$$
Indeed after reading the common $a$, the slope is $3^{\mathrm{wt}(Q_k(a))}$ and the intercept is $T^k(a)$. Since $Q_2$ is the identity, the second bit of the output difference for input unit 1 toggles precisely when the two exponents in this sign have odd sum. Toggling the input unit's second bit toggles the output's second bit, giving a symmetric two-state matrix. For $k\ge2$ these eigenvalues have distinct exact denominators $2^{k-1}$ and converge to zero. The entire relative shell now has one-step centered norm $O(2^t/\sqrt k)$, by comparison with independent binomial slope and uniform intercept. [Section limit and denominator proof](SECTION-LIMIT.md) · [Sharp affine merge time](AFFINE-MERGE-TIME.md)

Compile and run from the root:
```sh
c++ -O3 -std=c++17 05-knowledge/results/nim39_fraction_dynamics_20261210/wavelet_sections.cpp -o /tmp/math-wavelet-sections
/tmp/math-wavelet-sections
```
