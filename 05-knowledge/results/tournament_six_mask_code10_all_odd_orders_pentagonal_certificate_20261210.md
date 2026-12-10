# The final six-mask signed clock holds at every odd order

[Euler's code-10 calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796884029519199) established its eventual clock with a flat maximizing direction. The finite-order obstruction can also be excluded. In the [six-mask signed coding](tournament_six_mask_signed_sectors_exact_support_determinants_20261210.md), the actual maximum for code 10 at **every odd order** is
\[
 \boxed{H_{10}(n)=\frac{25n^2-25+16\,\mathbf1_{3\mid n}}{24}.}
\]
Together with the transitive law and the [codes 2, 40](tournament_six_mask_signed_sectors_2_40_exact_integer_clocks_20261210.md) and [4, 41](tournament_six_mask_signed_sectors_4_41_exact_integer_clocks_20261210.md) clocks, this gives all six signed types.

Use \(M_{ij}=|r_i^{\mathsf T}Sr_j|/2\) on the 32 rays. The integer ray score relaxation is \(x^{\mathsf T}Mx/4\); write
\[
 Q(x)=25(\mathbf1^{\mathsf T}x)^2-6x^{\mathsf T}Mx.
\]
Thus the deficit is \(Q(x)/24\). The lower bound uses the transitive preferred seams on rays \((0,7,15,31)\), with populations \((0,0,0,1),(1,1,0,1),(1,2,1,1)\) at \(n=1,3,5\), and adds \((2,2,1,1)\) for each further six vertices. These are feasible by alternating antipodal excesses. Their scores follow by direct calculation, or by the fixed stationary shift formula, and at \(3\mid n\) meet the global integer floor from the continuous ceiling \(25n^2/24\). At \(3\nmid n\) the only possible improvement would have \(Q=1\).

## A pentagon eliminates every population at the problematic floor

The five pairs of rays, in cyclic order, are
\[
 (0,31),\ (7,15),\ (1,3),\ (14,30),\ (2,6).
\]
Call their union \(U\). Both of the following are exact quadratic certificates, with replay below.

* Every profile satisfies \(Q(x)\ge6(\sum_{i\notin U}x_i)^2\). Thus no outside ray can be occupied at the floor \(Q=1\).
* If the population lies in \(U\) but uses all five pairs, choose one vertex from each pair, giving an integer vector \(v\) of five ones. Write \(x=y+v\). For each of the 32 possible choices of \(v\), \(Q(y+v)\ge24\) for all real \(y\ge0\). This rules out using all five pairs.

A profile left over fits one chart exactly. Inside \(U\), the weight matrix has an automorphism rotating the five pairs: on the ordered list \((0,31,7,15,1,3,14,30,2,6)\) its images are \((15,7,1,3,14,30,2,6,31,0)\). Thus assume the absent pair is \((1,3)\). The remaining rays are precisely the tight set **inside \(U\)** of the stationary chart \(A=(0,2,6,31)\), with masses \(p=(1,1,2,2)/6\). Outside \(A\) but inside that tight set use the order \((7,14,15,30)\).

Complete the square in the active chart. Its active tangent matrix is
\[
 H=\begin{pmatrix}6&4&2\\4&12&4\\2&4&10\end{pmatrix},
\]
and the outside quadratic in deficit units is \(y^{\mathsf T}Ry\), where
\[
 10R=\begin{pmatrix}2&-1&-4&3\\-1&8&7&-4\\-4&7&8&-1\\3&-4&-1&2\end{pmatrix}.
\]
For example these are obtained from \(H_{ij}=M_{0i}+M_{0j}-M_{ij}\), \(g_{y,i}=M_{yi}-M_{y0}\), and \(R_{yz}=25/24-(M_{yz}+g_y^{\mathsf T}H^{-1}g_z)/4\). Tightness makes the first-order deficit zero on these coordinates, and continuous maximality implies \(R\) is copositive: any fixed nonnegative outside vector at sufficiently small scale can use the unconstrained shifted active optimum, still strictly positive.

A positive integer outside loss is at least \(1/10\), already too much. For a zero of this copositive quadratic, its principal matrix on the positive support must be positive semidefinite and singular (vary in all support directions around that positive point). Of the 15 nonempty principal matrices only the pairs \((7,15)\) and \((14,30)\) have both properties, by checking their principal minors. Their primitive null counts are \((2,1)\) and \((1,2)\). In each direction the active center shift is integral: it is the active restriction of the difference between the two corresponding six-vertex stationary profiles on the adjacent charts. This follows also by solving the active square, whose optimizer is unique for fixed outside counts. Thus zero outside loss leaves the active rounding lattice unchanged. On the three nonbase active coordinates the error numerators \(e\) still have residues \(-n(1,2,2)\bmod6\); at \(n\equiv\pm1\bmod6\), \(\|e\|^2\ge9\). Since \(H-I\) has positive leading minors \(5,39,291\), the active deficit is at least \(9/144>1/24\). This excludes the floor in the final chart.

## Exact replay for the two global certificates

The support determinant test used in [the six signed ceilings](tournament_six_mask_signed_sectors_exact_support_determinants_20261210.md) works for nonzero diagonal as well: use \(H_{ij}=T_{oi}+T_{oj}-T_{ij}-T_{oo}\) when maximizing \(x^{\mathsf T}Tx\), and right hand side \(T_{oi}-T_{oo}\). This evaluates the stationary value on every strictly concave support. A minimum-support maximum is strict there, since a flat zero-sum direction lets one slide to the boundary. The following completes the two verifications without a search in tournament order.

~~~python
from fractions import Fraction as F
from itertools import product

r=6
edges=[(i,j) for i in range(1,r) for j in range(i+1,r)]
S=[[(i<j)-(i>j) for j in range(r)] for i in range(r)]
for k,(i,j) in enumerate(edges):
    if 10>>k&1: S[i][j],S[j][i]=-1,1
R=[[1]+[1 if i>>j&1 else -1 for j in range(5)] for i in range(32)]
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
SR=[[dot(row,x) for row in S] for x in R]
M=[[abs(dot(x,y))//2 for y in SR] for x in R]
G=[(0,31),(7,15),(1,3),(14,30),(2,6)]
U=[i for pair in G for i in pair]
B=[[25-6*M[i][j] for j in U] for i in U]

def maximum(T):
    n=len(T)
    out=None
    def pos(i,j):
        return 2*T[i][j]-T[i][i]-T[j][j]>0
    def go(o,S,d,J,N):
        nonlocal out
        L=[T[o][i]-T[o][o] for i in S]
        Y=[dot(row,L) for row in J]
        if all(y>=0 for y in Y) and sum(Y)<=d:
            q=F(T[o][o]*d+dot(Y,L),d)
            out=q if out is None else max(q,out)
        for z,k in enumerate(N):
            w=[T[o][i]+T[o][k]-T[i][k]-T[o][o] for i in S]
            g=[dot(row,w) for row in J]
            e=(2*T[o][k]-T[o][o]-T[k][k])*d-dot(w,g)
            if e<=0: continue
            J1=[[(e*x+g[i]*g[j])//d for j,x in enumerate(row)]+[-g[i]]
                for i,row in enumerate(J)]+[[-x for x in g]+[d]]
            go(o,S+[k],e,J1,[j for j in N[z+1:] if pos(k,j)])
    for o in range(n):
        go(o,[],1,[],[j for j in range(o+1,n) if pos(o,j)])
    return out

assert maximum([[M[i][j]+(i not in U and j not in U) for j in range(32)]
                for i in range(32)])==F(25,6)
for e in product((0,1),repeat=5):
    k=[2*i+b for i,b in enumerate(e)]
    v=[sum(row[j] for j in k) for row in B]
    q=sum(v[i] for i in k)
    T=[[-x for x in row]+[-v[i]] for i,row in enumerate(B)]
    T.append([-x for x in v]+[24-q])
    assert maximum(T)==0
~~~

The second certificate homogenizes \(Q(y+v)\ge24\) as \(Q(y+zv)\ge24z^2\) for all nonnegative \(y,z\). It replaces an unbounded small-order computation by 32 fixed, eleven-variable comparisons.
