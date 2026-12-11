# A nonlinear decoder saves three sites on the 257-cycle

**PROVED by finite binary certificates.** On the marked $257$-site norm circle let $S$ be cyclic shift and $A=1+S^{-8}+S^8+S^{-5}+S^5$. A decoder is any map $D$ with $AD(y)=y$ on the losing code $C=\operatorname{im}A$. The smallest centered observation radius is **116**. A translation-equivariant quadratic decoder attains it. Every Boolean decoder of radius 115 fails, even with a different Boolean function at every site. The optimal linear radius is 119. Thus Boolean nonlinearity strictly improves the optimum for the original marked rule itself. [Linear-radius certificate and definitions](PENTAD-AUTOMATA.md)

## The local phase that could hide a nonlinear decoder

All words and sums are binary. Set $n=257$, $k=16$, $c=8$, $f=1+X^3+X^8+X^{13}+X^{16}$ and $H=(X^{257}+1)/f$. The encoder is multiplication by $X^{-c}f$ on the cyclic polynomial ring. Its kernel $K=(H)$ has $2^{16}$ elements. Conjugating any valid decoder by a cyclic shift preserves correctness and locality. XOR all 257 conjugates: this yields an equivariant decoder of the same radius, since an odd number of copies of $y$ sum to $y$.

**PROVED reduction for this ring.** Suppose an equivariant decoder $D$ has radius $r$. On a full unconstrained input $x$, define its kernel-valued correction by
$$
 P(x)=D(fx)+S^c x.
$$
Both summands are preimages of $fx$, so $P(x)\in K$. It satisfies
$$
 P(x+h)+P(x)=S^c h\qquad (h\in K). \tag{1}
$$
Expand the vector-valued Boolean function in its unique squarefree algebraic normal form $P(x)=\sum_T v_T\prod_{t\in T}x_t$. Every coefficient lies in $K$, since it is an XOR of values of $P$. Equivariance gives $v_{T+j}=S^jv_T$. The constant coefficient is zero: the only shift-invariant binary words are the two constant words, and the all-ones word does not belong to $K$ because $A$ has five taps.

Flipping $x_t$ adds a pulse $S^tf$ to the target. On the output sites
$$
 I_t=[t+k+r+1,\ t+n-r-1]\pmod n
$$
the decoder window is disjoint from the pulse's entire supporting interval, and $S^c x$ does not change there either. Consequently $v_T$ vanishes on $I_t$ for every $t\in T$. For any nonzero proposed coefficient $v\in K$, compute $E(v)=\{t:v|_{I_t}=0\}$. Its allowed monomials must have $T\subseteq E(v)$. This enumeration accounts for arbitrary Boolean degree; a cutoff on polynomial degree would require a separate argument.

At $r=115$ each $I_t$ has ten sites. There are 255 cyclic orbits of nonzero kernel words, since 257 is prime and $K$ has no nonzero constant. Enumerating $E(v)$ once per orbit and all its subsets gives the following counts of allowed nonempty supports up to cyclic translation.

| Degree | 1 | 2 | 3 | 4 | 5 | 6 | Higher |
|---:|---:|---:|---:|---:|---:|---:|---:|
| Support orbits | 1 | 16 | 28 | 25 | 11 | 2 | 0 |

For each support $T$ choose the least cyclic representative in binary-integer order. Move the associated $v$ by the same shift. The admissible coefficients form a binary space; choose a basis for each. All 83 supports together give just 124 basis elements $(T,v)$. There is no stabilizer ambiguity because a nonempty proper support on the prime cycle has trivial stabilizer. Every possible phase $P$ is consequently a sum of some of the 124 maps
$$
 L_{T,v}(x)=\sum_{j\bmod n} S^jv\prod_{t\in T}x_{j+t}.
$$
Use (1) just for $h=H$, $x=0$ and $x=e_j$ for $0\le j\le17$. In coordinates $0,\ldots,15$ the resulting linear equations in the 124 coefficients are inconsistent. The replay generates the columns from the exact code and eliminates to $0=1$. This necessary condition rules out every section at radius 115 and hence at all smaller radii.

## A quadratic section at radius 116

Choose the global linear section on $C$ with multiplier $B=X^c f^{-1}\bmod H$. For each cyclic separation $1\le d\le128$ allow one unknown kernel vector $v_d$. Set
$$
 D(y)=By+\sum_{d=1}^{128}\sum_{j\bmod n} S^jv_d\,y_jy_{j+d}\qquad(y\in C).
$$
This is an equivariant section for every choice of the $v_d$. It has $128\cdot16=2048$ binary parameters. To make its output at zero depend only on the radius-116 window, it suffices to make it invariant under addition of every codeword supported in the 24-site complement. These codewords have basis $h_j=S^jf$ for $j=117,\ldots,124$: after shifting the complement to start at zero their ordinary polynomials are multiples of $f$ of degree at most 23. A basis of the full code is $S^t f$ for $0\le t<241$.

For each of the eight $h_j$, the Boolean derivative $D_0(y+h_j)+D_0(y)$ is affine in $y$ because the section has degree at most two. Force its constant value and its linear part on each of the 241 basis directions to vanish. These are exactly 1,936 binary equations. The replay solves them for the $v_d$ and substitutes its solution into every equation. Locality at the remaining sites follows by equivariance. To evaluate the resulting Boolean rule using only a window, choose any codeword completing that window and evaluate the displayed coordinate; the equations guarantee the same answer for every completion. This produces a genuine local rule even though its certificate uses full code coordinates.

The upper construction exploits a quadratic correction whose polarization is kernel valued. The lower proof retains every possible interaction, using the consecutive zero runs that a nonzero kernel coefficient can sustain. Kernel dimension alone gives neither of the two radii.

## A smaller example under four generator markings

At 17 the basic support $\{0,\pm1,\pm4\}$ has four distinct images under multiplication of site indices by a unit modulo 17. The radius here is measured in the ordinary adjacent-site metric, so a change of marking can change the answer.

| Noncentral taps | Optimal linear radius | Optimal unrestricted radius |
|---|---:|---:|
| $\pm1,\pm4$ | 3 | 3 |
| $\pm2,\pm8$ | 4 | 3 |
| $\pm3,\pm5$ | 4 | 3 |
| $\pm6,\pm7$ | 2 | 2 |

The second encoder is the square of the first. Their images and kernels coincide since the cyclic ring is squarefree. For this second encoder an explicit optimal rule uses local inputs $x_{-3},\ldots,x_3$. For an ordered pair $(a,b)$ write $M_{ab}=x_ax_b+x_{-a}x_{-b}$. Return
$$
 x_{-1}+x_0+x_1
 +M_{-2,-1}+M_{-2,0}+M_{-1,0}+M_{-3,1}+M_{-2,1}+M_{-3,2}.
$$
For each row, the complete proof enumerates the 512 codewords. Equivariance reduces the unrestricted rule to one shared Boolean truth table. On a codeword $y$, the XOR of the five table entries at its five tapped windows must equal $y_0$. These are linear constraints on the table bits, valid for every Boolean rule. The replay tests unrestricted impossibility at the smaller radius, a quadratic witness at the stated radius, and the corresponding linear bounds.

**Reproduction.** Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/nonlinear_decoder.py` from the repository root. The 257-site lower certificate examines all nonzero kernel words through their shift orbits. It uses 19 input words for the final contradictory equations, without enumerating the $2^{241}$ losing words. The unrestricted optima of the larger marked rings remain open here.
