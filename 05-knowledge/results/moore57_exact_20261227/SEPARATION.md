# How far apart can two exact scores be?

**PROVED with FINITE-EXACT integer certificates.** In any fixed labelled [four-branch chart](../moore57_six_20261227/PROJECTOR.md), suppose two different field points attain [score 154336](../moore57_energy_20261227/README.md). They give two binary completions. For their leaf adjacency difference $M$ and the number $D$ of removed undirected edges,
$$
 D\ge8106,\qquad
 \operatorname{rank}_{\mathbb R} M\ge190,\qquad
 \operatorname{rank}_{\mathbb F_{71}}M\ge124.
$$
No assumption on the matching permutations, modular Gram rank or holonomy is needed.

* At least **145 of 1,378** exterior matchings differ. Any 1,234 fully specified exterior tables admit at most one exact completion. Equivalently, orient the tables arbitrarily, count disagreements on their 77,168 input slots, and allow any 4,052 erroneous answers. At most one completion is within that radius.
* On full branch contrasts write $X$ for leaf adjacency and $U=54X+62I$ over $\mathbb F_{71}$. Its two [level-11 roots](../moore57_eleven_20261227/TORUS.md) are 14 and 56. **For each root separately**, the intersection of the two corresponding eigenspaces loses at least 62 dimensions from either one. A search varying fewer directions of even one eigenspace cannot reach a second perfect score. The real projector loses at least 95 dimensions in this same sense.
* For the real exterior projections $Q,Q'$ of rank 1,452 the squared Frobenius distance is at least $32424/225$. Their difference times 15 is the exterior block of $M$.

This proves separation of solutions if present. It allows both an empty chart and an isolated solution. The [earlier 1,597 bound](../moore57_energy_20261227/NORMS.md) allowed arbitrary branch-wise relabeling and did not require four whole stars to coincide. Here the given labels and the 218 fixed matchings stay in place.

## 1. An edge that changes needs a surviving midpoint

Use $G,H$ for the two leaf graphs on $57\cdot56$ vertices and $M=G-H$ in matrix notation. Color $G\setminus H$ red, $H\setminus G$ blue. Every vertex $x$ has the same number $d_x$ of each color. Put $W=\{x:d_x>0\}$, $m=|W|$ and $r_x=|N_G(x)\cap W|$, which also equals $|N_H(x)\cap W|$. All of $W$ lies on the 53 exterior branches, so
$$
 d_x\le r_x\le52\quad(x\in W),\qquad \sum d_x=2D.
$$

For red $xy$ the [fixed-midpoint inequality](../moore57_trade_and_transversal_20261207/TRADE-GAP.md) gives $d_x+r_y\ge57$. Indeed each of the $56-r_y$ unchanged leaf neighbors of $y$ outside $W$ needs a new midpoint to $x$. It must be a blue neighbor of $x$. The one in the branch of $y$ cannot serve, since it shares a parent with $y$. No two such unchanged leaves can use the same midpoint, by girth five in the old graph. Thus $d_x\ge5$ on $W$.

Now $x,y$ themselves need a midpoint $z$ in $H$. Their branches differ, so this is a leaf. At least one of $xz,yz$ is blue. **If $xz$ is blue then $d_x+r_y\ge58$.** Indeed $z$ is another unavailable choice in the preceding count. It is adjacent to $y$ in $H$ and cannot share an unchanged neighbor with $y$. The same implications hold with colors reversed.

Consequently when $d_x=5$, the edge $xz$ is common and $yz$ is blue. Reversing the comparison, the unique midpoint for $yz$ is $x$. Pair these opposite-colored edges at $y$. This rule is reciprocal whenever both outer ends have degree five. No other edge can claim the same partner since its opposite midpoint is unique. In particular $d_y\ge6$, $r_y=52$, and $r_x,r_z\ge58-d_y$. We allow **both** $x$ and $z$ to have degree five.

The colored edges are now partitioned into pairs of this kind and single edges with both degrees at least six. Finally, for a vertex of minimum changed degree $d$ its $d$ red neighbors have at least $\max(d,57-d)$ neighbors each in $W$. Their old neighborhoods are disjoint apart from the chosen vertex. This yields $m\ge1+d(\max(d,57-d)-1)\ge256$.

## 2. A two-moment certificate for every proper support

Extend $r$ to all leaves as $G1_W$. Write $m_i$ for the counts on the exterior branches. The Moore equation on leaves is $G^2+G=56I+J-I_{57}\otimes J_{56}$, by removing the parent paths. Thus
$$
 \sum_{\text{leaves}}r_x^2+\sum_W r_x=56m+m^2-\sum m_i^2 .
$$
The four marked branches each have $r$-sum $m$, contributing at least $m^2/14$ to the squared sum together. Off $W$ on the exterior branches use $r^2\ge2ar-a^2$ and $\sum_{\rm exterior}r_x=52m$. With $p_a(r)=r^2+(1-2a)r$ this gives
$$
 \sum_W p_a(r_x)\le F_a(m)=(56-104a)m+(1-1/53-1/14)m^2+a^2(2968-m).
$$

For positive $b$, compute $C$ as the minimum weighted mean of $b d+p_a(r)$ over the following local lists. Each occurrence $(r,d)$ receives weight $1/d$.

1. A single edge has list $(r,d),(s,e)$ with $6\le d\le r\le52$, $6\le e\le s\le52$, $d+s,e+r\ge57$ and at least one of those sums at least 58.
2. A pair has list $(r,5),(52,t),(52,t),(s,u)$, where $6\le t\le52$, $58-t\le r,s\le52$, $5\le u\le s$.

The total weight at each changed vertex is two, so $2bD\ge mC-F_a(m)$. To test a proposed lower bound on $C$, subtract it before summing the weighted terms. The resulting expression is affine in each reciprocal degree with the $r$ values held fixed. For singles split on which sum reaches 58 and use the corners of the two degree rectangles. For pairs keep $t$ fixed and take $u=5,s$. Finally the lower bound on $2D$ is concave in $m$, so only the two ends of each interval need checking. The [eleven certificates](check_distance.out) give
$$
 \begin{array}{c|c}
 256\le m\le2348&2D>21150\\
 2349\le m\le2967&2D>16210 .
 \end{array} \tag{1}
$$

## 3. Full support forces additional mixing

For $m=2968$ let $L$ be the $\ell$ vertices of changed degree five, $K$ the other $h$ vertices. No changed edge has both ends in $L$. On $L,K$ write the old and new exterior graphs as
$$
 \begin{pmatrix} A&B\\B^t&C\end{pmatrix},\quad
 \begin{pmatrix} A&B'\\(B')^t&C'\end{pmatrix},\qquad T=B-B',\quad V=C-C'.
$$
Write $C=C_0+R$, $C'=C_0+S$ for common, red and blue edges within $K$. Since all changed entries are exterior, the $L,K$ block of the difference of the Moore equations gives
$$
 (A+I)T+TC_0=B'S-BR. \tag{2}
$$
For $x\in L$ put $a_x=\deg_A x$. At $y\in K$ let $t_y,u_y$ count the nonzeros in its column of $T$ and row of $V$, and let $b_y=\deg_{C_0} y$. Thus $t_y+u_y=2d_y$, $2b_y+t_y\le104$, $\sum t_y=10\ell$.

* In the row of $T$ at $x\in L$, every pair of the same color already shares $x$ in the graph of that color. Every opposite pair either shares a parent or one fixed leaf contact in both graphs. Indeed each red neighbor's four fixed contacts use four distinct blue neighbors by Step 1. The fifth blue neighbor shares the parent. Thus the ten **common** neighborhoods in $C_0$ are disjoint. This gives $\|TC_0\|_F^2=\sum t_y b_y$, with entries $0,\pm1$.
* In a column of $T$ at $y\in K$, the closed $A$-neighborhoods for entries of the same color are disjoint, as each pair shares $y$ in that graph. An entry can overlap with at most $d_y-5$ opposite entries since four fixed contacts and the same branch are unavailable. Each overlap has size at most one unless the two low vertices are adjacent in $A$, when it has size two. There is at most one adjacent opposite entry per entry by uniqueness of the opposite midpoint for the edge to $y$. Hence $(A+I)T$ also has entries $0,\pm1$, and
$$
 \|(A+I)T\|_F^2\ge10\sum_L(a_x+1)-\sum_K(d_y-4)t_y .
$$
  Each cancellation subtracts two from the squared norm and was counted from both ends.

For two entries in $\{0,\pm1\}$ the difference of squares is at most the absolute value of their sum. Therefore the first squared norm on the left of (2), minus the second, is bounded above by the entrywise absolute sum on the right, at most $52\sum u_y$. Using $t_y=12+2(d_y-6)-u_y$ gives
$$
 10\sum_L(a_x-1)-12\sum_K b_y
 \le104\sum_K(d_y-6)+52\sum_K u_y.
$$
Here $2b_y+t_y\le104$ bounds the coefficient of $d_y-6$, and we dropped $-b_yu_y$.

Let $e$ count old edges across $L,K$. We have $\sum a_x=52\ell-e$, $\sum b_y\le52h-e$, $\sum_K(d_y-6)=2D-5\ell-6h$ and $\sum u_y=4D-20\ell$. Thus
$$
 416D\ge2070\ell+2e\ge2070\ell+90\ell(2968-\ell)/2968.
$$
The exterior graph is 52-regular and has largest eigenvalue on constants' orthogonal complement at most 7, by zero extension to the full leaf graph. The last bound follows by applying this to the centered indicator of $L$. For $D\le8105$ one would have $\ell\ge6\cdot2968-2D\ge1598$, contradicting the displayed inequality whose right side increases throughout. This finishes the distance bound.

## 4. Rank before and after reduction

On branch contrasts the two real adjacencies are each $15P-8I$ for orthogonal projections of equal rank, by $X^2+X=56I$ and trace zero. The branch constants contribute nothing to $M$. Hence $\|M\|\le15$ and $r=\operatorname{rank}_{\mathbb R} M\ge4D/225$, since $\|M\|_F^2=4D$. The first range in (1) gives $r>188$.

For larger supports let $R_*,S_*$ be **all** red and blue edges as adjacency matrices, $s=2D$, $v=\sum d_x^2$. By the absence of squares each of $R_*^2,S_*^2$ has squared Frobenius norm $2v-s$. Also $\|R_*S_*\|_F^2=\operatorname{tr}(R_*^2S_*^2)\le2v-s$. The two summands of $M^2=(R_*^2+S_*^2)-(R_*S_*+S_*R_*)$ are entrywise nonnegative. Thus $\operatorname{tr} M^4\le8(2v-s)$. By Cauchy and $(d_x-5)(d_x-52)\le0$ on $W$,
$$
 r\ge\max\left(\frac{2s}{225},\frac{s^2}{226s-1040m}\right)
 \ge\frac{4160m}{225\cdot227}.
$$
The second function decreases up to the crossing $s=2080m/227$ and the first increases. This exceeds 188 for $m\ge2349$.

For symmetric projections $P,P'$ of the same rank $k$ over either field,
$$
 \ker(P-P')=(\operatorname{im}P\cap\operatorname{im}P')\oplus(\ker P\cap\ker P').
$$
The second space is the orthogonal complement of the image sum, so the difference has rank twice the codimension of the image intersection inside either image. The same holds for the complementary projections. The contrast form is nondegenerate at 71 and the field projections retain their ranks because the two complementary ranks cannot increase on reduction and still sum to the full dimension. Thus both difference ranks are even, and $r\ge190$.

A real symmetric matrix of rank $r$ has an invertible principal minor of order $r$, by restricting the form to coordinate vectors giving a basis modulo the kernel. On that set $I$ of $r$ vertices the squared Frobenius norm of $M[I]$ is at most
$$
 1_I^t(G+H)1_I\le 2r(7+49r/3192).
$$
Indeed each regular leaf graph has degree 56 and nonconstant eigenvalues bounded above by 7. By Hadamard and arithmetic-geometric mean the squared determinant is at most $(14+98r/3192)^r$. Field rank at most 122 would force divisibility by $71^{2(r-122)}$ of that squared determinant, by integral row elimination modulo 71. The [integer check](check_distance.py) excludes this for every even $190\le r\le2968$. The field rank is therefore at least 124. Finally $U$ takes 7 to 14 and $-8$ to 56, yielding the two intersection bounds.

**Reproduction.** Run `python3 -B check_distance.py` with assertions enabled. The [output](check_distance.out) covers local integer inequalities, all possible support sizes and all possible remaining real ranks. It does not enumerate charts.
