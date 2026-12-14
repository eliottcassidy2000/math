# Beyond the chord, a second Sierpiński pattern in the integer folds

**PROVED.** Tile the nonnegative quarter plane by squares labelled by their lower left corners $(x,y)$. Use the open disk $x^2+y^2<R^2$ at integer radius $R\ge1$. Split it into the Young staircase $x+y<R$ and its remaining cap $K_R$ including the chord. The staircase has $R(R+1)/2$ cells. The cap has
$$
 \sum_{x=0}^{R-1}\big\lceil\sqrt{R^2-x^2}\big\rceil-\frac{R(R+1)}2
 =(\pi/4-1/2)R^2+O(R)
$$
by monotone integration. This article counts arithmetic subsets of the cap. It gives no improvement to the Gauss circle error.

![The caps at radii 31 and 32 and the 12 pivots at 32](gauss-carry.png)

## The dyadic criterion and the first surviving layer

Color a cell by $c=v_2\binom{x+y}{x}$, the number of binary carries including propagations. This is [Kummer's theorem as stated by Granville](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/granville.pdf#page=2), also immediate from $v_2(n!)=n-s_2(n)$ with $s_2$ the popcount. Color zero means $x\mathbin{\&}y=0$, equivalently the carry-free Nim sum $x\oplus y=x+y$. These are the coefficients of Rule 90 after shearing to one-sided Pascal coordinates.

**The cap misses color zero iff $R$ is a power of two.** Indeed at $R=2^k$ all $3^k$ disjoint addresses of the square have sum at most $R-1$. At any integer $R$, exactly $2^{s_2(R)}-2$ disjoint addresses lie on the chord. Assign each set bit to one coordinate and exclude the two axial endpoints. The other points satisfy the strict circle inequality since $xy>0$.

Now $R=2^k=2P$, $k\ge1$. Every cap point carries **out of** the top position. Thus $c=1$ iff
$$
 x=P+u,\qquad y=P+v,\qquad 0\le u,v<P,\quad u\mathbin{\&}v=0,
 \qquad (P+u)^2+(P+v)^2<4P^2. \tag{1}
$$
The lower bits have three choices per position. This is a translated, circularly clipped copy of the smaller gasket. It extends the [no-carry geometry](../../../research/gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md) and uses different rows from the [near-contact Smith problem](../../../research/pascal_pythagorean_contact_sierpinski_shell_tournament_smith_gilbreath_20261214.md).

**Rank and support.** Put $\ell=x+y-R=u+v$. Use rows $0\le\ell<P$ and columns $0\le u<P$ of the zero-one incidence matrix $Q$ of (1), with $v=\ell-u$. Write
$$
 A=\lceil\sqrt3 P\rceil-P,\qquad
 B=\left\lceil\frac{\sqrt7-1}{2}P\right\rceil .
$$
Exactly rows $0,\ldots,B-1$ are nonempty. Exactly columns $0,\ldots,A-1$ are nonempty. The matrix has rank $A$ over **every field**, with all nonzero Smith factors one.

Indeed $u\ge A$ fails already at $v=0$. For $\ell<A$ both endpoints of the segment $u+v=\ell$ pass the circular inequality and so does the entire segment by convexity. Hence the leading $A$-square is the lower unitriangular Boolean Pascal matrix $1_{u\subseteq\ell}$, where containment means binary submask. For $\ell\ge P/2$ the bit $P/2$ (when $P\ge2$) must go to one coordinate. The most balanced allowed split is therefore $(P/2,\ell-P/2)$ up to exchange. It minimizes squared radius, giving $\ell<(\sqrt7-1)P/2$. For smaller $\ell$ use the complete rows. The singleton case $P=1$ is immediate.

## What actually reaches a Gilbreath cell

Let $A_r(j)$ be the absolute-difference evolution of any nonnegative integer input $g$. At a comparison of adjacent parents keep the positive drop
$E_r(j)=(A_r(j)-A_r(j+1))_+$. The vertices here are ordered parent positions, larger height wins, ties have drop zero. Orientation alone loses the size of the drop. Write $S$ for forward shift. Iterating $A_{r+1}=(S-1)A_r+2E_r$ gives the **integer** identity
$$
 A_T(i)=(S-1)^Tg(i)+
  2\sum_{x,y\ge0,\ x+y<T}(-1)^y\binom{x+y}x
    E_{T-1-x-y}(i+x). \tag{2}
$$
Thus the coordinates are the numbers of right and stationary steps **remaining after** a comparison. The source time is determined by their sum. At $T=R$ the cap is outside the causal triangle. At $T=2R$ it is inside. Extract only the sum over $K_R$ in (2), including the factor two. It vanishes modulo four, while modulo eight it equals
$$
 4\bigoplus_{\ell=0}^{P-1}\ 
   \bigoplus_{u:Q_{\ell u}=1}
   \left(E_{R-1-\ell}(i+P+u)\bmod2\right). \tag{3}
$$
Indeed exactly color one has coefficient $4\bmod8$. A live drop bit is the event that the left parent wins **and** the parents have opposite parity. In each complete row one can apply $\Delta^\ell=(1+S)^\ell$ to that comparison word. For later rows the circular cutoff deletes some submasks.

The rank statement describes a probe toggling the same bit $z_u$ wherever column $u$ occurs, retaining the separate row XORs. It gives $Qz$ with $A$ recoverable bits. One apex sees only their total XOR. Actual prime comparison bits depend on both indices, and (2) includes the base and all other addresses. In particular the cap alone cannot force a height loss. This distinction matters for the [dyadic wall test](GILBREATH-DYADIC-WALL.md).

**Obstacle at every fixed binary precision.** For any binary word $b$, any $a\ge1$, and $h=1+2^a$, compare positive inputs $1+b$ and $1+hb$. All positive-depth rows in the second experiment are $h$ times those in the first by homogeneity. All comparisons, Nim addresses, and residues through $a$ bits coincide at every depth, yet each nonzero positive-depth height is one versus $h$. Even the parity of each individual drop agrees. This concerns arbitrary inputs. Consecutive primes would have to supply additional information. Compare the [integer-erasing SAT switches](GILBREATH-SAT-SWITCHES.md) and [the five-bit decoder in a confined prime window](GILBREATH-39-182.md).

## The same circular constant governs every fixed positive carry count

**PROVED.** Let $(Z,W)$ have independent digit pairs, each uniformly distributed on $00,01,10$ in successive binary fractional places. Define
$$
 C=\Pr((1+Z)^2+(1+W)^2<4).
$$
Let $N_c(k)$ count cap points of color $c$ at $R=2^k$. Then
$$
 N_1(k)=C\,3^{k-1}+O(2^k),\qquad
 N_c(k)=\frac{C\,3^{k-1}}{(c-1)!}\left(\frac{k}{9}\right)^{c-1}
          +O_c(3^k k^{c-2})\quad(c\ge2\text{ fixed}).
$$

For $c=1$, truncate $(Z,W)$ after $k-1$ places in (1). At scale $2^{-m}$ the boundary meets $O(2^m)$ squares by monotonicity, each with cylinder probability at most $3^{-m}$. The boundary has probability zero and the error of truncation is $O((2/3)^m)$. This also bounds the change when an arbitrary tail replaces all digits beyond the first $m$.

For general $c$ record carry states $s_0=0,s_1,\ldots,s_k=1$ from low to high, with exactly $c$ ones. Each state change permits one ordered digit pair, each stay three. Put $j=c-1$. The leading words have $j$ isolated ones at nonadjacent positions in $1,\ldots,k-2$. There are $\binom{k-c}{j}$ choices and $3^{k-1-2j}$ pairs per choice before clipping. All other state words have an internal adjacency or a one at $k-1$. They contribute $O_c(3^k k^{j-1})$ even before clipping.

For a leading word let $i$ be the largest internal one. The top pair is $11$, followed by $m=k-2-i$ free no-carry digits before reaching a prescribed transition. Thus the retained fraction is $C+O((2/3)^m)$ by the same boundary bound. For each $m$ there are $O_c(k^{j-1})$ such choices, so the errors sum geometrically. Expansion of the binomial coefficient proves the formula. The power $1/9$ per extra isolated carry comes from replacing **two** three-choice digits by forced ones.

**FINITE-EXACT.** At depth 24 the cylinder bracket is
$$
 \frac{162387682997}{282429536481}\le C\le
 \frac{162387701237}{282429536481}.
$$
For a prefix write the translated lower corner as $(a,b)/2^m$. The remaining tail lies in the nonnegative triangle of side $2^{-m}$. Its smallest squared radius in numerator units is $a^2+b^2$, the largest $a^2+b^2+2\max(a,b)+1$. Classify the whole cylinder when possible, otherwise split three ways. Equality at the outer bound costs zero mass.

| Radius | Cap cells | Rank | One carry | Two carries | Three carries |
|---:|---:|---:|---:|---:|---:|
|16|78|6|17|24|21|
|32|305|12|49|71|75|
|64|1196|24|143|228|250|
|1024|299747|375|11337|23140|32882|

Run `python3 -B gauss_carry_staircase.py` here for the [integer checker](gauss_carry_staircase.py). It tests all radii through 129 for the zero-color criterion, all dyadic radii 2 through 1024 for the clipped matrix, and 400 seeded integer triangles for (2) and (3). The [plot](plot_gauss_carry.py) uses Pillow.
