# Two disjoint flips measure the missing two-path covers

The [three-visit triangle switch, §2](../three_visit_triangle_switch_20261117/README.md) gives three consecutive odd heights on a transitive receiver and constructs a literal flip between the upper two. The [two-scale receiver census](../chanpak_pair_67_69_20261114/TWO_SCALE_AND_PORTS.md) already has the same three height formulas. Here one middle tournament supports **both** edits. Its two physical edges differ in what they do to labelled Hamilton cycles. Their fourth corner measures the path covers that prevent independent addition. Changing the two contact sets on the same five old vertices then gives a new placement of the Farey unit-gain condition, together with an exact exclusion at the exponent-61 midpoint.

## A physical three-height window for every receiver

**PROVED with finite coefficient certificates.** Use the five old vertices $0,1,2,3,4$, with outgoing neighbours in that order given by
$$
 \{1,2\},\quad \{3,4\},\quad \{1,3,4\},\quad \{0,4\},\quad \{0\}.
$$
A nonempty receiver tournament $B$ beats old vertices $0,1,4$ and loses to $2,3$. Let $h=H(B)$, and let $s,t$ count its ordered covers by two and three nonempty directed paths. Each cover uses every vertex exactly once. Mark $e=0\to1$ and $f=2\to3$. Directed Hamilton cycles are counted up to cyclic rotation. Each row gives literal counts after the indicated reversals.

| Reversed arcs | Ordinary Hamilton paths | Hamilton cycles | Cycles through the marked pair $0,1$ | Cycles through the marked pair $2,3$ |
|---|---:|---:|---:|---:|
| Neither | $29h+21s+4t$ | $3h+s$ | 0 | $h$ |
| $e$ | $27h+21s+4t$ | $3h+s$ | 0 | $h$ |
| $f$ | $31h+21s+4t$ | $3h+s$ | $h$ | $h$ |
| Both | $23h+18s+4t$ | $2h+s$ | 0 | 0 |

In particular, reversing $e$ at the middle preserves the set of labelled Hamilton cycles. Reversing $f$ at the same middle removes $h$ cycles and creates $h$ different cycles. All four tournaments are strongly connected since their cycle counts are positive. The mixed difference (both minus the two single edits plus neither) is $-3(2h+s)$ in paths and $-h$ in cycles. Here $2h+s$ counts ordered covers by two paths with empty parts allowed. For example, the two single-edit heights recover $h$ from their difference. The four heights then recover $s$ by the mixed difference and $t$ from the middle. A missing statistic of the receiver can be measured by the failure of two disjoint edits to add.

**Coefficient proof.** In each ordinary path delete the receiver and remember which gaps of the resulting old-vertex permutation contained runs of $B$, allowing both boundary gaps. Each old backward step requires an occupied gap. For an interior gap $x,y$ occupancy is allowed precisely if $x\to B\to y$. Every eligible forward gap and eligible boundary gap can be chosen independently. An old order with $r$ required and $k$ optional gaps contributes $z^r(1+z)^k$ with degree zero discarded. The coefficient at degree $j$ multiplies the ordered $j$-path cover count of $B$. For cycles fix one old vertex to remove rotation and use cyclic gaps. For cycles carrying a marked arc, treat its endpoints as a single ordered block with its internal gap forbidden. On the five displayed rows this enumerates at most $5!$ old orders per entry of the table. The general run-composition identity is inherited from [Euler gluing, §§4 and 6](../chanpak_matching_folds_branching_20261122/EULER-GLUING.md). The [executable finite sum](CYCLES.py) supplies every coefficient.

With $B$ transitive of width $w$, the three central heights become $4\cdot3^w+9\cdot2^w+\{-3,-1,1\}$. The two distinct edges share their actual middle. At $w=1$ the lower edge is $27\leftrightarrow29$, centered on the perfect number 28. At $w\ge3$ the two centers are respectively 2 and 4 modulo 8. At $w=2$ they are 70 and 72. These exhaust the unit-gain cases for this square. The other two edges differ by $4h+3s$ and $8h+3s$, and $h=1$ forces a transitive receiver by the odd-cycle expansion. Thus exponent 3 is the only Euclid–Euler perfect-number midpoint in this square at any receiver size.

**FINITE-EXACT minimality in the stated search.** Start with an old marked edge of gain $\pm2$ on at most five vertices. Add one transitive block with a mixed contact set and require a gain of absolute value two at *every* positive width, a nonconstant path count, and a nonempty common set of Hamilton cycles at width one that stays identical across the flip at all widths. There is no such growing profile on at most four old vertices. At five there is exactly one pair of path and cycle coefficient profiles, the lower and middle above. This counts distinct profiles, allowing multiple labelled presentations. The census fixes the old arc $0\to1$, exhausts the other orientations and proper nonempty contact masks, and compares every coefficient. Bounded gain at all widths forces the higher run coefficients of the difference to vanish, since its largest nonzero run index is also its largest exponential base. Integer independence of the surjection functions $j!{w\brace j}$ follows by evaluation at successive widths.

## Two arbitrary receivers and a Farey determinant

**PROVED with a finite coefficient certificate.** Keep the five old rows and reverse only $e$. Now let $A$ beat old vertices $1,3,4$, let $D$ beat only vertex $4$, and orient $A\to D$. All other incidences with either receiver point toward that receiver. Write $a=H(A), b=P_2(A), c=H(D), d=P_2(D)$, with nonempty ordered two-path covers as above. After and before reversing $e$, respectively, the numbers are
$$
 H_1=37ac+22bc+13ad+8bd,\qquad
 H_0=39ac+20bc+15ad+8bd.
$$
The two sides share **all $ac$ labelled Hamilton cycles**. To obtain the coefficients use the previous cut proof with each gap independently containing an allowed subsequence of $(),(A),(D),(A,D)$. The marked-cycle polynomial is zero at both ends. Thus this construction reduces the exact gain condition to
$$
 e_*=(H_0-H_1)/2=a(c+d)-bc
       =\det\begin{pmatrix}a&b\\c&c+d\end{pmatrix}.
$$
In particular $e_*=\pm1$ means that $b/a$ and $(c+d)/c$ are Farey neighbours. This specifies a relation between the *actual* two receiver profiles. Their midpoint still depends on the exterior contacts.

The profiles $(91,1074)$ and $(5,54)$ give $91\cdot59-1074\cdot5=-1$. Use upper-triangle row-major bit strings `111001111111100111110` (seven vertices) and `1101111111` (five vertices), where 1 orients forward. The physical flip at order 17 is **662823 to 662825**, keeping all **455** cycles. It has a nontransitive receiver on each side of the interface. The script computes the profiles independently by subset dynamic programming and ordered bipartition. For the relation to the other realization of this Farey pair and its different midpoint, see the [session synthesis](README.md).

## Exact inverse at exponent 61

**PROVED algebraically. FINITE-EXACT exclusion at $E_{61}$.** In the two-receiver construction the midpoint is
$$
 M=38ac+21bc+14ad+8bd.
$$
Elimination gives
$$
 D_1=24a^2+27ab+8b^2,\qquad
 c=\frac{aM-(14a+8b)e_*}{D_1},\qquad
 d=\frac{e_*-(a-b)c}{a}.
$$
The two positive quadratic forms have discriminant $-39$. Multiplication gives the integral identity
$$
 M^2-Me_*+10e_*^2=
 D_1(59c^2+43cd+8d^2).
$$
Therefore one can recover *all* possible integral profiles for a fixed target and sign. Enumerate divisors $D_1$ of the left side and all representations by the first quadratic form, then apply the formulas for $c,d$. This permits receiver tournaments of arbitrary finite orders. The proper automorphism group of this primitive positive binary form is $\{I,-I\}$ since its discriminant is below $-4$. Both signs are included in the enumeration.

At $M=2^{60}(2^{61}-1)$, sign $-1$ gives no integral solution with $a,c>0$ and $b,d\ge0$. Sign $+1$ gives exactly
$$
 (a,b,c,d)=(6297750913893017697479340681491,\,
 18400363071613622266966200166319,\,2466,\,4739).
$$
The proposed $c$ is even. Every tournament has odd Hamilton path count, and ordered two-path covers also occur in pairs by reversing the order of the two parts. There is a separate order obstruction. Cutting each path on $n$ vertices at its $n-1$ interior gaps gives distinct ordered two-path covers, so $P_2(T)\ge(n-1)H(T)$. The displayed ratios force orders at most three and two, respectively. Hence these contacts exclude the exponent-61 flip even with arbitrary receivers. The exclusion is specific to this exterior and these two contact sets.

Reproduce from this directory with `python3 -B CYCLES.py` and `gp -fq CYCLES-inverse.gp`. The [PARI/GP computation](CYCLES-inverse.gp) certifies primality of every factor, uses all primitive and imprimitive representations, substitutes every candidate back into the two input equations, and runs the 662824 positive control.
