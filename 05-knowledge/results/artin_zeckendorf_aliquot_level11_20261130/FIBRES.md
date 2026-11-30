# The 21 ambiguous pairs are the edges of a seven-vertex complete graph

**PROVED.** Use the strongly connected unit-spacer ribbon $T_m$ with anchors $v_0,\ldots,v_m$ for $m\ge1$. Let $U_m(t)$ weight each packing of disjoint directed odd cycles by $t$ per cycle. Its Hamiltonian path count is $U_m(2)=3^m$. Set $S_m=(3^m-1)/2$ and $A_m=a_{3^m}$ for the normalized level-11 newform. At precision $7^b$ their joint reading leaves 21 unordered pairs in the period $48\cdot7^{b-1}$. On this same tournament, full uncoloured pack counts distinguish 18 of those pairs. Three colours suffice for all 21. Four colours give the following description and an optimal one-bit test. [Full and marked packing dictionary](../zeckendorf_aliquot_permutohedron7_20261130/README.md) · [Hecke and aliquot fibers](DIGITS.md)

Compute $P=U_m(4)$ and $Q$, the four-coloured packing count with the first seam inactive. Regard both as residues modulo seven. Form
$$
 x=P,\qquad y=-(3P+Q)/2.
$$
Among the 48 phases that can support ambiguity, $(x,y)$ runs through every ordered pair in $\mathbb F_7^2$ except $(0,0)$. Within this layer two distinct phases have equal $(S,A)$ readings exactly when their pairs are reverses. Thus the 21 doubletons are naturally indexed by the 21 edges of $K_7$. The other six phases in this layer give $(x,x)$ with $x\ne0$. Taking representatives $0,\ldots,6$, the single bit $[x<y]$ separates every ambiguous pair. Zero extra bits would leave all 21 unresolved.

At $m=61$, precision seven gives $(S_m,A_m)=(1,1)$, admitting $m=13,25\bmod48$. Here the uncoloured counts already distinguish the candidates, with residues $5$ and $2$. The four-colour pairs are $(1,2)$ and $(2,1)$ respectively. The observed bit chooses $13$. At precision 49 this particular exponent is already unique since $7\nmid62$. All the readings concern a strongly connected tournament of count $3^{61}$. This is an inverse within the ribbon family.

## What the uncoloured count remembers

Write $R=7^{b-1}$. By the fiber theorem, every ambiguous phase lies on $m+1=Rk$. Its companion is determined by $k'\equiv24+7k\bmod48$. Reduction to $m\bmod48$ is a bijection from this 48-element layer since $R$ is coprime to 48. On that reduction the companion always satisfies
$$
 m'\equiv7m+30\pmod{48},
$$
since $24R\equiv24\bmod48$.

The uncoloured count $U_m(1)=F_{2m+1}$ has successive residues $1,2,5,6,6,5,2,1$ over $m\bmod8$. The companion modulo 8 is $6-m$. Comparing these eight entries shows that equal readings require $m\equiv3,7\bmod8$. The former are exactly the fixed points. In the latter case $k\equiv0\bmod8$ and the distinct companions differ by $24R$ modulo $48R$. These are three doubletons. Even measuring $F_{2m+1}\bmod7^b$ leaves all three, since the odd-index Fibonacci sequence has period $8R$ there. The marked weighted count $J_m=(2^{m+2}-(-1)^m)/3$ also agrees on each pair since its period divides $6R$. [Odd Fibonacci and marked periods, §4](../zeckendorf_aliquot_permutohedron7_20261130/README.md)

## Three colours suffice

For any weight $t$, split packings according to whether their last seam is inactive or active. An inactive last seam contributes all the previous configurations. An active last seam either begins a run after an inactive seam (weight $t$), or extends an existing run (two choices). The resulting transfer matrix has rows $(1,1),(t,2)$, trace 3 and determinant $2-t$. Hence
$$
 U_0=1,\quad U_1=1+t,\quad U_{m+2}=3U_{m+1}+(t-2)U_m.
$$
At $t=3$ the period divides 16 modulo 7. The 16 values beginning at $m=0$ are
$$
 1,4,6,1,2,0,2,6,\quad 6,3,1,6,5,0,5,1.
$$
Iteration gives the initial pair again. Compare the value at $m$ with that at $7m+30$. Equality occurs precisely when $m\equiv3\bmod8$, which is already fixed modulo 48. Hence the single residue $U_m(3)\bmod7$ resolves every ambiguity at every depth. Among positive colour counts, three is minimal for one unrestricted packing evaluation modulo seven. The weights one and two fail as above.

## Why four colours reveal the complete graph

Work over $\mathbb F_{49}$. At $t=4$ the transfer polynomial $X^2-3X-2$ is irreducible, with discriminant $17\equiv3\bmod7$. Write its roots as $\delta,\bar\delta=\delta^7$. Their norm is $-2\equiv5\bmod7$, of order six. Thus $\delta$ has order 48, by the same order argument as for the Hecke polynomial. For $Z=\delta^{m+1}$ one has
$$
 P=\operatorname{Tr}(cZ),\qquad \operatorname{Tr}(c)=1,\qquad \operatorname{Tr}(c\delta)=1.
$$
Indeed the two trace conditions specify the initial values $U_{-1}=U_0=1$ of the $t=4$ recurrence. Existence and uniqueness of $c$ follow from the nondegenerate trace pairing on the basis $1,\delta$. It has $c\ne-\bar c$ by the first condition and $c\ne\bar c$ since $c=1/2$ would give $\operatorname{Tr}(c\delta)=3/2$. Therefore the $\mathbb F_7$-linear forms $\operatorname{Tr}(cZ),-\operatorname{Tr}(\bar c Z)$ are independent. Indeed proportionality forces $\bar c/c$ to be a base-field element of norm one, hence $\pm1$.

For $m\ge1$, the same ribbon with its first seam inactive gives exactly $Q=U_{m-1}(4)$. At $m=0$ take $Q=1$ by the empty convention. The recurrence and the two initial values at $m=0,1$ give
$$
 \operatorname{Tr}(Z)=(5P+Q)/2.
$$
As $c+\bar c=1$, the other linear form is $P-\operatorname{Tr}(Z)=-(3P+Q)/2=y$. The two forms identify the field with $\mathbb F_7^2$ as a vector space. The primitive generator visits every nonzero vector. The involution $m\mapsto7m+30$ sends $Z$ to $-\bar Z$, which interchanges the two forms. This proves the complete-graph description and gives the bit using only packs of the same ribbon. Either endpoint seam gives $Q$, since reversing a unit-spacer word preserves the run weights.

## The explicit eleventh-power map

Choose $\alpha$ as in the Hecke proof. Then $\delta=\alpha+2$ obeys the four-colour polynomial in $\mathbb F_{49}$. The relation $\alpha^2=-\alpha-3$ gives $\alpha^{11}=93+253\alpha$ before reduction, so in the residue field
$$
 \delta=\alpha+2=\alpha^{11},\qquad Z=z^{11},\qquad z=\alpha^{m+1}.
$$
The eleventh power permutes $\mathbb F_{49}^{\times}$ since $\gcd(11,48)=1$. In particular this identifies the Hecke and packing realizations directly, without choosing a discrete logarithm to pass from one to the other.

Here is a decoder for the *unordered* pair $\{x,y\}$ using just $S,A\bmod7$. Set $d=\alpha-\bar\alpha$, $d^2=3$, $D=d A_m$, and $N=3(1+2S_m)$. Compute $p_0=2,p_1=D,p_{j+2}=Dp_{j+1}+Np_j$. These are the power sums of $z,-\bar z$, so $p_{11}=Z-\bar Z$. The trace conditions on $c$ give $c=1/2-d/6$. Thus the sum and squared difference of the two sought residues are
$$
 x+y=-dp_{11}/3,\qquad (x-y)^2=p_{11}^2+4N^{11}.
$$
Both expressions lie in the base field. They give the unordered pair by a square root in $\mathbb F_7$, and the measured bit gives its order if distinct.

Only the aliquot reading needs precision beyond seven. The base-field computation and bit determine $m\bmod48$, and $1+2S_m\bmod7^b$ determines $m\bmod6R$ since 3 generates the units. Combining these compatible residues yields $m\bmod48R$. Thus $(S_m\bmod7^b,A_m\bmod7,[x<y])$ already gives the entire phase at every depth.

**FINITE-EXACT.** Run `python3 FIBRES.py` from this directory. It checks the ordered coordinates, surviving ambiguities, and bit on every exponent through $7^4$. The indefinite-depth claim follows from the preceding proof.
