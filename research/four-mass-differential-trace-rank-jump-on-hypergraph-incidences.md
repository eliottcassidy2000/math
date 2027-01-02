# When two sheets merge: a rank jump for incidence tensors

Over $\mathbb C$ fix the spectator coordinates in [Kias Henry's four-mass note, pp. 4–6](https://zenodo.org/records/25641080). Use the stated **local model**, not an assertion of global positive geometry. At the double point the completed equations give $A=\alpha N$ with $\alpha^2\det N=0$, $\det N=63/32$; the transverse model on the lifted divisor is $w=z^2$. The differential trace of $h(z)\,dz$ has coefficient
$$\lambda_w(h)=\frac{h(\sqrt w)-h(-\sqrt w)}{2\sqrt w}.$$
This is not the usual scalar field trace. In $A_w=\mathbb C[z]/(z^2-w)$ it just takes the coefficient of $z$ in the basis $(1,z)$, also at $w=0$. Hence it is regular, not the missing logarithmic pole.

## A tensor test on that coefficient

Use one multilinear copy per hyperedge:
$$F_{r,w}(x_1,\ldots,x_r)=\lambda_w(x_1\cdots x_r), \qquad x_i=a_i+b_i z.$$
Off the fold it is a signed sum of two evaluation products, equivalent by invertible changes and scaling to the two-state diagonal tensor. At the fold it is
$$F_{r,0}=\sum_i b_i\prod_{j\ne i}a_j=W_r.$$
The ordinary scalar trace at zero would instead be $2\prod_i a_i$. Thus the regular differential trace keeps precisely the first-order term the scalar trace loses.

For a finite multihypergraph with edges of size at least two, tensor these forms over edges and group incidences at each vertex, with separate coordinates even when two edges meet there. Call the result $T(w)$; write $m$ for the number of edges. This is a model assigning a separate fold to each edge, not a claim that those edge copies occur independently inside the amplituhedron. The off-fold tensor is the usual binary hypergraph tensor.

If a cut crosses all edges, ordinary, border and asymptotic rank are $2^m$ off the fold. At zero the last two are still $2^m$: the degeneration gives the border upper bound, and the cut flattening is a product of rank-two flattenings, including at zero. This also gives the asymptotic lower bound on all grouped tensor powers. For the asymptotic upper bound one can interpolate the constant term of $T(w)^{\otimes k}$ from $O_H(k+1)$ nonzero samples of rank $\le2^{mk}$.

## Ordinary rank: an additional term beyond the cut

For any partition into three blocks $A,B,C$, let $a,b,t$ count edges meeting exactly $AC,BC,AB$, respectively, and $r$ count edges meeting all three. Then
$$\boxed{R(T(0))\ \ge\ 2^{a+b+r}+2^{\min(a,b)}(2^{r+t}-1).}$$

This needs no matrix multiplication exponent hypothesis. In the pure rainbow case the bound specializes to the familiar $2^{r+1}-1$ lower bound for [powers of the tripartite W state](https://arxiv.org/abs/0910.0986); the additional step below retains the rectangular wires. In particular, if a cut crosses all edges and at least one edge has size three or more, split its side containing at least two vertices of that edge. Then $t=0$, $r\ge1$, and the ordinary rank **strictly jumps**, despite unchanged border and asymptotic ranks.

**Proof.** Group parties by the partition, which cannot increase rank. On each nonempty edge-block, the all-$a$ product and the one-$b$ sum are linearly independent. In these coordinates a two-block edge is a rank-two matrix and a three-block edge is $W_3$. One-block edges contribute removable local factors. Thus the $C$-slice space in the other two parties has dimension $D=2^{a+b+r}$ and is, up to invertible coordinates,
$$I_{2^t}\otimes\mathrm{Mat}_{2^a,2^b}\otimes
  \mathrm{span}\{I_2,N\}^{\otimes r},\qquad
 N=\begin{pmatrix}0&1\\0&0\end{pmatrix}.$$
Indeed the two slices of $W_3$ are the swap and a single diagonal matrix unit; swapping columns gives the indicated pair. The $AC,BC$ edges index all matrix units independently.

After reordering factors, each slice is $2^t$ copies of a block upper triangular matrix, with a common rectangular block $L$ repeated $2^r$ times on the diagonal. Its rank is at least $2^{r+t}\operatorname{rank} L$ by repeating a nonsingular subminor. The map to $L$ is onto.

Suppose the grouped tensor has an $R$-term decomposition. Restrict to the indicated $D$-dimensional third party. Select $D$ of the third-party factors as a basis and take slices in its dual basis. Any combination of $l$ of these slices has matrix rank at most $R-D+l$: only those $l$ and the other $R-D$ terms remain. Put $s=2^{\min(a,b)}$. Some combination of at most $s$ slices has $L$ of rank $s$. Indeed a fixed maximal minor of $L$ is a nonzero homogeneous polynomial of degree $s$ in slice coefficients, by surjectivity. Keep just the variables of one nonzero monomial, then evaluate off its zero set over $\mathbb C$. Comparing the two ranks gives $R-D+s\ge2^{r+t}s$, as claimed.

## An infinite tournament family

Take as edges all cyclic triangles of the carousel on $2k+1$ vertices, where $i$ beats the next $k$ sites. Use $C=0,\ldots,k-1$, and split $k,\ldots,2k$ consecutively into $A,B$ of sizes $u,v$, $u+v=k+1$. Both shores are transitive, so all $m=(2k+1)k(k+1)/6$ triangles cross and $t=0$. For $k+i$ the number of pairs in $C$ closing a triangle is $i(k-i)$, and for $k+i,k+j$ with $i<j$ there are $j-i$ completing sites in $C$. Summing,
$$a=u(u-1)(3k-u+2)/6,\quad b=v(v-1)(3k-v+2)/6,\quad r=uv(k+1)/2.$$
In particular $k=2h-1$, $u=v=h$ gives $r=h^3$ and $a=b=h(h-1)(5h-1)/6$. For seven sites, $(a,b,t,r)=(3,3,0,8)$. Ordinary rank goes from **16384 to at least 18424**, with border and asymptotic rank unchanged. This is not an exact ordinary-rank claim.

```python
from itertools import combinations
for k in range(2,22):
    for u in range(1,k+1):
        v=k+1-u
        P=[2]*k+[0]*u+[1]*v
        S=[set(P[q] for q in (x,y,z))
           for x,y,z in combinations(range(2*k+1),3)
           if max(y-x,z-y,2*k+1+x-z)<=k]
        a,b,t,r=[S.count(set(J)) for J in [(0,2),(1,2),(0,1),(0,1,2)]]
        assert t==0 and a+b+r==len(S)==(2*k+1)*k*(k+1)//6
        assert 6*a==u*(u-1)*(3*k-u+2) and 6*b==v*(v-1)*(3*k-v+2)
        assert 2*r==u*v*(k+1)
        if (k,u)==(3,2): print(2**len(S),2**len(S)+(1<<min(a,b))*((1<<r)-1))
```
