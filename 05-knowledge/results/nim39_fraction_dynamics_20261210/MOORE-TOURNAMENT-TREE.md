# A two-variable spectrum linking the primitive-triple tree, odd Moore cycles and Weierstrass sheets

Use the tournament in which vertex $i$ beats $j$ when $\det(v_i,v_j)>0$, on nonzero real vectors with distinct projective directions. The observations are the signs of an alternating form; negating both vectors globally preserves all arcs. All graphs in this note are finite and labeled when counting marked choices. As abstract tournaments these are exactly the locally transitive tournaments, meaning each in- and out-neighborhood is transitive. This characterization and the unrefined count are classical. The spectrum below jointly marks the number of cyclic triangles and the automorphism order. [Rank-two characterization](https://arxiv.org/abs/2110.05188) · [Brouwer's enumeration](https://ir.cwi.nl/pub/6805/6805D.pdf) · [Repository necklace coordinates](../hardy_a000568_local_order_necklace_moves_20261211.md) · [Carousel score-distance theorem](../regular_carousel_root_flip_isometry_degree_flux_20261212.md)

## The same signed sheets on a tree and a cubic

Order the projective lines around $\mathbb{RP}^1$ and take representatives $u_1,\ldots,u_n$ in a chosen half-circle in increasing angular order. Then $\det(u_i,u_j)>0$ for $i<j$. Choosing actual lifts $v_i=\sigma_i u_i$, $\sigma_i\in\{-1,1\}$, makes the arc go forward exactly when the signs agree. A cyclic triangle is exactly an alternating subsequence of signs of length three. Keep the signs if actual arcs matter. The unoriented lines alone allow $2^{n-1}$ distinct marked tournaments.

* On the primitive Pythagorean tree, the ray of Euclidean parameters $(2k,1)$ for $k\ge1$ gives $(4k^2-1,4k,4k^2+1)$. The Berggren branch $(m,s)\mapsto(m+2s,s)$ takes one such pair to the next. The leg vectors have distinct positive slopes (their angles are $2\arctan(1/(2k))$). Any $n$ vertices on this one ray, ordered by their slopes, realize the whole sign family. The signs are choices of orientation of each leg vector; the unsigned tree does not specify them. [Berggren coordinates and their projective action](BERGGREN-GAME.md)
* On a fixed nonsingular real short Weierstrass curve $y^2=x^3+Ax+B$, take $n$ distinct abscissae in an interval where the cubic is positive, and choose one lift $P_i$ over each. Under elliptic inversion $P\mapsto-P$ the functions $y,xy$ are both odd. The actual comparison gives
$$
  \det\begin{pmatrix} y_i & x_i y_i \\ y_j & x_j y_j\end{pmatrix}
        = y_i y_j(x_j-x_i).
$$
Thus the same entire spectrum occurs on **each** real smooth curve of this form. More generally an odd rational function belongs to $y\mathbb R(x)$: write a function uniquely as $f(x)+y g(x)$ in the function field and apply inversion. Wherever two odd functions are regular and give distinct projective directions, their determinant comparison is again in the same class. This reading retains sheet choices and projective order. It does not identify the curve coefficients or its group law. Branch points, poles and proportional vectors have to be excluded because their comparisons tie. [Different cubic reading and the role of signs](CUBIC-CLOCKS.md)

**The degree-two Moore graph can be read back from the tournament.** At odd size $n=2m+1$, alternating signs in projective order give outgoing differences $2,4,\ldots,2m$ modulo $n$ on the index circle. In the cyclic coordinate with generator 2 these are steps $1,\ldots,m$. Each arc of step $k$ lies in exactly $k$ directed triangles: for the arc $0\to k$, the third vertex lies in $\{m+1,\ldots,m+k\}$. Arcs having just one such witness therefore form a **canonical directed Hamiltonian cycle**, even after forgetting all coordinates. Its underlying graph has degree two, diameter $m$, and $2m+1$ vertices, attaining the degree-two Moore bound at every diameter $m\ge1$. Conversely, orienting that cycle and comparing by its forward half reconstructs the tournament. This realizes the entire infinite degree-two family on a single *marked* ternary-tree ray. The cycle's universal cover is the two-way infinite path; the ternary tree enters by providing the parameter pairs. [The separate Petersen Moore selector](FERMAT-CLOCK.md)

**Two different topologies.** The reachability topology has open sets closed upward under directed paths. A transitive tournament gives a chain with $n+1$ opens. Any cyclic planar determinant tournament contains a directed triangle whose rays positively span the plane. Every other ray therefore beats and loses to at least one member of this triangle, hence is in its strong component. The resulting reachability topology is indiscrete. For a distinct comparison use the **orbit topology**, all subsets invariant under the tournament automorphisms. Its atoms are exactly the vertex orbits. It is discrete for a transitive tournament and indiscrete for the odd regular carousel. For the full intermediate spectrum see below.

The planar obstruction is sharp for ordered sums. If a tournament has multiple strong components, each determinant-realizable, and at least one contains a directed triangle, its minimum real skew representation rank is **four**. Rank two is excluded above. For an upper bound choose planar representatives $v_i$ for their respective components and distinct integer levels $t_i$ increasing in component order. The alternating pairing on $(v_i,1,t_i)$ giving $\det(v_i,v_j)+M(t_j-t_i)$ realizes all arcs for sufficiently large $M$. Thus an additional pair of coordinates suffices for every such condensation chain.

## Each size, with both triangle count and symmetry retained

For an abstract tournament $T$, let $C(T)$ count cyclic triangles and put
$$
 C_{\max}(n)=
 \begin{cases} n(n^2-1)/24,&n\text{ odd},\\n(n^2-4)/24,&n\text{ even},\end{cases}
 \qquad G(T)=C_{\max}(n)-C(T).
$$
Indeed $C(T)=\binom n3-\sum_i\binom{d_i^+}2$, with the maximum attained at degrees as equal as the mean permits. The constructions here attain this bound at each size. The whole skew-adjacency spectrum stays constant throughout the sheet family: the skew adjacency matrices are diagonal-sign conjugates of the transitive matrix. Its characteristic polynomial is $((\lambda+1)^n+(\lambda-1)^n)/2$ (an eigenvector has a constant consecutive ratio $(\lambda-1)/(\lambda+1)$ whose $n$th power is $-1$). The ordinary zero-one adjacency detects $C(T)$ via $\operatorname{tr}(A^3)/3$.

Define $h_i=2d_i^+-(n-1)$, $e_n=\mathbf1_{2\mid n}$. The triangle formula gives $8G=\sum_i(h_i^2-e_n)$. Extend the ordered signs antiperiodically, $\sigma_{i+n}=-\sigma_i$. Mark each position by $R$ when the next sign differs and by $D$ when it agrees. The resulting length-$n$ cyclic word has an odd number of $R$'s. Conversely every such marked word gives one sign sheet up to global negation. In the circular projective order the successive centered scores satisfy
$$
 h_{i+1}=-h_i\quad (R),\qquad h_{i+1}=h_i-2\quad (D).
$$
For equal neighboring signs all external vertices compare alike and the earlier of the two wins internally. For different signs the two external verdicts are opposite and $d_i^++d_{i+1}^+=n-1$. The same argument at the seam uses the change of half-circle representatives. A word with odd many $R$'s acts on a starting height as $h\mapsto-h+c$, so its closing height is **unique**. At even size the two transitions from $h=1$ both reach $-1$ and must still be counted separately.

**PROVED.** The following two-variable polynomial counts abstract planar tournaments at every $n\ge1$:
$$ \mathcal U_n(q,u)=\sum_{[T]}q^{8G(T)}u^{|\operatorname{Aut}(T)|}. $$
On the heights $1-n,3-n,\ldots,n-1$ form the matrix
$$
 M_n(q,t)_{hk}=q^{h^2-e_n}
   \big(t\mathbf1_{k=-h}+\mathbf1_{k=h-2}\big),\quad
 P_n(q)=\tfrac12\left[\operatorname{tr}M_n(q,1)^n-
                          \operatorname{tr}M_n(q,-1)^n\right].
$$
Then with the usual Möbius function $\mu$,
$$
 B_p(q)=\sum_{d\mid p,\ d\text{ odd}}\mu(d)P_{p/d}(q^d),
 \qquad
 \mathcal U_n(q,u)=\sum_{\ell\mid n,\ \ell\text{ odd}}
            \frac{u^\ell}{n/\ell}\,B_{n/\ell}(q^\ell).
$$

The trace counts marked closed height walks, projecting to odd reflection parity. Uniqueness of the closing height identifies them with the marked sheets. For three distinct vertices, $-S_{ij}S_{jk}S_{ki}$, with $S$ the skew adjacency, recovers the cyclic orientation of their three projective lines. Consequently every isomorphism preserves projective cyclic order and hence is a rotation (sizes one and two follow directly). A rotation preserves the tournament precisely when it preserves the reflection word. For necessity, rotate the ordered chart, including the sign change across the seam; the new signs must equal the old signs up to a single common factor because all their pairwise products agree. The converse follows by the same reconstruction. A word of least period $p$ thus has cyclic automorphism group of order $\ell=n/p$. This repetition factor must be odd. The height walk repeats with the same primitive period dividing $p$ by uniqueness, and $e_p=e_n$. The cost multiplies by $\ell$. Möbius inversion extracts the primitive marked periods and division by $p$ passes to rotation classes.

## The triangle spectrum at a prescribed orbit topology

**PROVED.** A group of order $\ell$ in this family acts freely on vertices. Its orbit topology has $p=n/\ell$ atoms of equal size and exactly $2^p$ opens. Every odd divisor $\ell$ of $n$ occurs, by repeating a primitive word with one reflection. Always $\ell\mid G$. At the specified order $\ell$ the largest attainable deficit is $\ell C_{\max}(p)$, realized by repeating a transitive $p$-sheet (its automorphisms are trivial). The smallest deficit is as follows.

* For odd $n$, the sole zero-deficit sheet is the fully reflecting word. A descent cannot join two zero heights. This is the regular carousel with $\ell=n$. For each proper divisor $\ell$, the minimum is $\ell$. In the primitive odd period $p\ge3$ the centered degree deviations $h/2$ can take the values $0,-1,+1,0$ at three successive transitions and stay zero elsewhere. The two descents enclose one reflection. The unique negative site forces least period $p$. This gives deficit one on that period.
* For even $n$, **every available orbit topology occurs at maximal triangle count**. On even period $p$ use one descent from $+1$ to $-1$ and $p-1$ reflections. All doubled heights remain $\pm1$ and the single descent forces primitivity.

At an odd prime size only the carousel gives the indiscrete orbit topology. Every other planar tournament gives the discrete orbit topology, including strongly connected examples whenever such examples exist. At powers of two the orbit topology is always discrete. Thus the two natural topologies and the triangle count carry different information even inside this restricted family.

**A sharp first break at odd sizes.** Write $b=h/2$, $B=\max_i|b_i|$ for an odd sheet. Any odd closed walk passes through zero: on the nonzero height graph both transitions reverse the parity of $|b|+\mathbf1_{b<0}$. To reach magnitude $B$ and return to zero, the walk visits each $-j$ on ascent in magnitude and $+j$ on descent, for $1\le j\le B$. Hence
$$G\ge\sum_{j=1}^{B} j^2.$$
This is attained by the single excursion $0,-1,\ldots,-B,B,\ldots,1,0$ with any extra zero loops. When $G<5$ it forces $B\le1$. Each nonzero stretch then starts at $-1$, alternates, and ends at $+1$. Its sites pair uniquely into consecutive dimers. Conversely any size-$G$ matching of the projective $n$-cycle produces this unique walk, since $n$ is odd and at least one site is vacant. Thus these low-deficit marked counts are exactly $\frac n{n-G}\binom{n-G}{G}$ for feasible $G<5$. At deficit five and $n\ge11$ the extra $n$ single excursions to magnitude two appear alongside the matching configurations.

**FINITE-EXACT.** At six vertices the two reflection words $001101,001011$ (one denotes $R$) both have deficit two, trivial automorphism group, discrete orbit topology and indiscrete reachability topology. They are distinct rotation classes. This is the first collision of the two exponents at any size. At odd sizes the first collision is at seven, witnessed by $0010101$ and $0110111$ in the same cell. At eight, even two maximizers with trivial automorphism can be nonisomorphic. The pair of exponents is a census coordinate, not a complete isomorphism invariant. From this directory run `python3 -B moore_tournament_spectrum.py 11` to compare the transfer and primitive-period formula against direct orientation and triple counts on every marked sheet up to global sign. [Verifier](moore_tournament_spectrum.py)
