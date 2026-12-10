# The cyclic law is sharp at eleven, twelve, and thirteen masks

December 10, 2026. For a regular tournament of odd order \(n\), the maximum sum of the absolute pairwise readings of \(r\) binary masks is
\[
 \boxed{L_r(n)=\frac{(r^2-1)n^2-r^2+\gcd(r,n)^2}{24}}
 \qquad(r=11,12,13).
\]
The [cyclic interval construction](tournament_five_mask_sharp_joint_law_and_general_cyclic_lower_bound_20261210.md) provides the lower bound. The upper bound uses the [anchor symmetrization](tournament_eleven_mask_all_anchored_sectors_symmetrization_bound_20261210.md), then recursively deletes coordinates only in the **empty-intersection** sector. No enumeration of all signed objectives in these dimensions is needed.

Use \(C_r=(r^2-1)/24\). All ceilings below are coefficients of \(n^2\) in the signed **ray** bound, unless they explicitly refer to an integer score. They apply to arbitrary centered sign arrays, without a regularity assumption on the signed orientation attached to the other side of the pairing. This matters for transposing at small orders.

## Anchors close the deletion recurrence

A bad face has Pfaffian of absolute value 3. Call an objective anchored if its bad faces have nonempty intersection. If this intersection is empty, **every** one-coordinate deletion is nontransitive: for each coordinate some bad face avoids it. Let \(A_r\) bound the anchored nontransitive sector and \(B_r\) bound the whole nontransitive sector. Each pair of masks survives \(r-2\) of the \(r\) deletions, so
\[
 B_r\ \le\ \max(A_r,\ r B_{r-1}/(r-2)).
\]
In this inequality \(B_r\) may be understood as the exact supremum, or the right-hand side used to define a certified bound.

The anchor replay below and the [exact star values](tournament_nine_mask_sharp_law_and_common_triple_pfaffian_star_20261210.md), continued at [order ten](tournament_ten_mask_sharp_law_common_pair_pfaffian_cut_20261210.md), give
\[
 A_7\le13/7,\quad A_8\le5/2,\quad A_9\le29/9,\quad A_{10}\le161/40,\quad
 A_{11}\le1621/330,\quad A_{12}\le2951/500 .
\]
For \(r=7,\ldots,10\) the nonstar anchored ceilings from symmetrization are below \(1.79,2.43,3.152,3.96\), respectively. The three individual anchored ceilings at twelve, in order of intersection size \(1,2,3\), are \(5.759,5.837,5.902\). These last decimals denote rational bounds, not estimates.

At thirteen, for a strict common-single or common-pair objective, use the [anti-periodic word deletion rule](common_single_anchor_pfaffian_odd_necklace_classification_20261210.md) to average the three order-twelve anchored ceilings and the transitive ceiling \(143/24\). Deleting the anchor itself gives a transitive objective. The largest averages for common-single and common-pair objectives occur at deletion histograms \((1,8,2,2)\) and \((2,0,9,2)\), respectively, with columns denoting transitive and the three anchored core sizes. Both averages are below \(6.95\). The order-thirteen star is the sole bracelet with gap multiset \((1,1,10)\). Its direct symmetrization certificate gives less than \(6.968=871/125\). So \(A_{13}\le 871/125\).

Starting with the [six-mask nontransitive bound](tournament_six_mask_signed_sectors_exact_support_determinants_20261210.md) \(B_6\le31/24\), this gives
\[
 B_7\le13/7,\quad B_8\le5/2,\quad B_9\le29/9,\quad
 B_{10}\le145/36,\quad B_{11}\le1595/324,\quad
 B_{12}\le319/54,\quad B_{13}\le377/54=7-1/54 .
\]
The gaps below \(C_{11},C_{12}\) beat the entire cyclic rounding loss at odd \(n\ge11,13\) respectively. At thirteen \(B_{13}\) beats the rounding loss for \(n\ge21\); the star bound \(6.968\) already suffices for \(n=13,15,17,19\).

### The small remaining empty-intersection cases at thirteen

In an empty-intersection objective on ten coordinates, at most seven deletions are stars (common-triple sectors). To prove this, put a graph on the coordinates whose edges are two-element hitting sets for the bad faces. The neighbors of \(v\) are precisely the intersection of bad faces surviving deletion of \(v\), so a star deletion has degree three. If such a vertex \(v\) exists, let \(T\) be its three neighbors. The bad faces avoiding \(v\) are all \(T\cup\{x\}\) for \(x\) outside \(T\cup\{v\}\), by the five-face rule. Thus every neighbor of an outside vertex \(w\notin T\cup\{v\}\) belongs to \(T\): any pair involving \(w\) and one other vertex outside \(T\) misses \(T\cup\{x\}\) for a suitable \(x\). If \(w\) is a star deletion it consequently has all three neighbors in \(T\). Some bad face misses a member of \(T\), since the original intersection is empty. That face must contain \(v\) and every such outside \(w\), by the hitting-edge property, so there are at most three outside stars plus the four vertices of \(T\cup\{v\}\).

Keep integer floors at each deletion step, and at order ten separate at most seven star nine-mask bounds from the other three nonstar bounds. For the latter at nine use the maximum of the symmetrized nonstar anchored ceiling \(3.152\) and the integer empty-intersection bound. This gives the following integers, which include the anchored alternatives at every step through twelve:

| \(n\) | nontransitive 10 | nontransitive 11 | nontransitive 12 | empty-intersection 13 | target at 13 |
|---:|---:|---:|---:|---:|---:|
| 13 | 680 | 831 | 997 | 1178 | 1183 |
| 15 | 905 | 1106 | 1327 | 1568 | 1568 |
| 17 | 1163 | 1421 | 1705 | 2015 | 2016 |
| 19 | 1453 | 1775 | 2130 | 2517 | 2520 |

For example at \(n=15\) the star-nine bound is 725 and the nonstar-nine bound 722 or less (the integer empty bound is 722). The ten-mask empty case is bounded by \(\lfloor(7\cdot725+3\cdot722)/8\rfloor=905\). The later floors are direct applications of the empty-intersection recurrence. For smaller odd orders transpose the centered sign array and use the already proved dimensions through eleven as needed. Their proofs give the **ray** upper bounds even at even transposed population, and the cyclic formula is symmetric in the two sizes.

## Transitive sectors

The transitive sector at eleven was already checked in the anchor note. At \(r=12,13\), on prefix rays the \(W\) row mean is \((r^2-1)/6\); its negative inverse on the tangent space is the cycle Laplacian divided by \(2r\). For the outside rows \(w_i\) the maxima of the outside row sum and of \(2rW_{ij}+\sum_t\Delta w_i(t)\Delta w_j(t)\) are \((264,528)\) and \((340,680)\), respectively. The completion of the square bounds all outside coefficients by the row mean minus \(2-2/r\). Thus at nonzero outside population \(h\) the score loses at least \((1-1/r)(2nh-h^2)/2\), greater than the full cyclic rounding loss when \(n\ge r\). The exact prefix formula applies, and smaller orders are again covered by transposition.

## Exact certificate code

Use the ray constructor, integer weight function, and positive-adjugate routine from the [eleven-mask anchor replay](tournament_eleven_mask_all_anchored_sectors_symmetrization_bound_20261210.md), with their names \(rays,wt,adj\_positive,dot\). The following uses scaled integer entries for the inverse. The error in each entry is at most \(1/10^6\); adding the product of the two input \(\ell^1\) norms in scaled units makes every comparison a rigorous upper bound.

~~~python
from itertools import combinations
from fractions import Fraction as F

def bracelet_words(m):
    for j in range(3,m+1,2):
        for P in combinations(range(m),j):
            e=tuple(int(i in P) for i in range(m))
            if e!=min(a[k:]+a[:k] for a in (e,e[::-1]) for k in range(m)):
                continue
            w=[1]
            for b in e[:-1]: w.append(-w[-1] if b else w[-1])
            yield w

def core(w):
    m=len(w)
    P=[i for i in range(m) if w[i] != (w[i+1] if i+1<m else -w[0])]
    if len(P)==1: return 0
    if len(P)>3: return 1
    return 1+sum((P[(i+1)%3]-P[i])%m==1 for i in range(3))

def certificate(w,R,W):
    m=len(w)
    A=[(1<<i)-1 for i in range(m)]
    o=A[0]; D=A[1:]; O=sorted(set(range(len(R)))-set(A))
    h=[abs(dot(w,b)) for b in R]
    def U(i,j): return 2*W[i][j]+max(h[i],h[j]) # twice the symmetrized W
    det,J=adj_positive([[U(i,o)+U(o,j)-U(i,j)-U(o,o) for j in D] for i in D])
    Q=10**6
    J=[[a*Q//det for a in row] for row in J]
    norm=lambda a:sum(map(abs,a))
    b=[U(i,o)-U(o,o) for i in D]
    v=[dot(row,b) for row in J]
    G={i:[U(i,j)-U(i,o) for j in D] for i in O}
    V={i:[dot(row,G[i]) for row in J] for i in O}
    N={i:norm(G[i]) for i in O}
    bound=max(Q*U(o,o)+dot(b,v)+norm(b)**2,
              max(Q*U(i,o)+dot(G[i],v)+N[i]*norm(b) for i in O),
              max(Q*U(i,j)+dot(G[i],V[j])+N[i]*N[j] for i in O for j in O))
    return F(bound,8*Q)

for r,cap in [(7,F(179,100)),(8,F(243,100)),(9,F(394,125)),(10,F(99,25))]:
    R=rays(r-1); W=wt(R)
    assert max(certificate(w,R,W) for w in bracelet_words(r-1)
               if core(w)<3) <= cap

R=rays(11); W=wt(R)
C12=[F(143,24),F(5759,1000),F(5837,1000),F(5902,1000)]
for w in bracelet_words(11):
    assert certificate(w,R,W)<=C12[core(w)]

for w in bracelet_words(12):
    if core(w)<3:
        assert (C12[0]+sum(C12[core(w[:i]+w[i+1:])] for i in range(12)))/11 <= F(139,20)
R=rays(12); W=wt(R)
assert certificate([1]*10+[-1,1],R,W) <= F(871,125)

for r,mean,peak in [(12,264,528),(13,340,680)]:
    W=wt(rays(r))
    A=[(1<<i)-1 for i in range(r)]
    O=sorted(set(range(len(W)))-set(A))
    D={i:[W[i][A[(t+1)%r]]-W[i][A[t]] for t in range(r)] for i in O}
    assert max(sum(W[i][j] for j in A) for i in O)==mean
    assert max(2*r*W[i][j]+dot(D[i],D[j]) for i in O for j in O)==peak
~~~

The empty-intersection case is not automatically weak enough by counting bad faces. It closes here because anchored objectives and empty-intersection objectives use genuinely different recursions, with a bounded number of star deletions supplying the last integer step.
