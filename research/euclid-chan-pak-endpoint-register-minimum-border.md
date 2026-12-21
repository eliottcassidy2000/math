# Minimum public border for a specified endpoint register

[Hadamard's worst-case theorem](hadamard-chan-pak-single-probe-endpoint-rank.md) uses $n-1$ public vertices for an arbitrary register. For a **specified** register the exact number can be smaller. Only two ranks are needed, and there are just two small exceptions if the public tournament is unrestricted.

Subtract the parity baseline as in Hadamard's formula, giving the alternating matrix $D$. Choose any reference vertex $0$ and let $T_{ij}=D_{ij}+D_{i0}+D_{0j}$ for $i,j\ne0$. Write $v=\operatorname{rank}D$ and $u=\operatorname{rank}T$. The form $T$ is the restriction of $D$ to the even-sum subspace, in basis $e_i+e_0$, so $u$ does not depend on the reference. Either $v=u$ or $v=u+2$.

| Core parity | Rank case | Arbitrary border: exact size | Transitive border: exact size |
|---|---|---:|---:|
| even | $v=u$ | $u$, except $u=2$ needs 3 | $u+\mathbf{1}_{u\equiv2\pmod4}$ |
| even | $v=u+2$ | $u+1$ | $u+1$ |
| odd | $v=u$ | $u$ | $u+\mathbf{1}_{u\equiv4\pmod6}$ |
| odd | $v=u+2$ | $u+1$, except $u=0$ needs 2 | $u+1+\mathbf{1}_{u\equiv0\pmod6}$ |

These are public-border sizes for the specified **top mod-four coefficient register**, not for an exact path count or with an additional strong-connectivity requirement.

## Proof

For the public path matrix $K$ from the source, let $B=K+K^\mathsf{T}$, $l=K1$, and let $A$ be the alternating matrix obtained by adjoining $l$ as the last column and row of $B$, with last diagonal 0. Write $(R,R^+)=(\operatorname{rank}B,\operatorname{rank}A)$. If $R^+=R$, the realizable matrices are exactly those with $v\le R$. If $R^+=R+2$, they are exactly those with $u\le R$. This is the single-border image formula in the source. In particular every border on $b$ vertices has $b\ge u$ and $b+1\ge v$.

Append a transitive block of size four in even parity or six in odd parity, with every cross arc directed forward. The cross block $W$ of $B$ has nonzero entries only in its first two new columns: for an endpoint with at least two earlier new vertices the suffix subsets are evenly split by parity with even cardinality. The new block $C$ is invertible; its inverse has zero upper-left $2\times2$ corner. The first two entries of $C^{-1}l_{\rm new}$ both equal 1. Thus the Schur update to the old $B$ is zero, as is the update $W(1+C^{-1}l_{\rm new})$ to the old $l$. Both ranks rise by exactly the block size.

For transitive borders the initial $(R,R^+)$ table is:
- even parity, sizes 0 through 3: $(0,0),(0,2),(0,2),(2,4)$;
- odd parity, sizes 0 through 5: $(0,0),(0,0),(2,2),(2,4),(2,4),(4,6)$.

Apply the block increment and then the image formula; this gives the last column of the table. For unrestricted borders in even parity, a six-vertex border with outgoing masks [4,1,2,7,15,31] has $R=6$, covering sizes congruent to 2 modulo four from 6 upward. On two vertices no nonzero even-length public return connects distinct endpoints, so $u=v=2$ needs three. For odd parity the four-vertex border with outgoing masks [8,1,3,6] has $R=4$; the seven-vertex border [8,1,3,6,15,31,63] has $(R,R^+)=(6,8)$. Appending six covers the exceptional residue classes of the transitive table; the one-vertex odd-return matrix is zero, so $u=0,v=2$ needs two. This proves the unrestricted column.

For example at K5, a register with $(u,v)=(2,2)$ needs two public vertices, not the worst-case four. One with $(u,v)=(2,4)$ needs three, even with the transitive restriction.

## Number of registers at each cost

Put $m=n-1$. The change of basis $(e_0,e_1+e_0,\ldots,e_{n-1}+e_0)$ is a bijection between registers and pairs $(T,c)$, with $c$ an arbitrary $m$-bit column. There are
\[
 N_m(u)={m\brack u}_2\frac{|\operatorname{GL}(u,2)|}{|\operatorname{Sp}(u,2)|}
\]
choices of alternating $T$ of rank $u$: choose its radical and a nondegenerate alternating form on the quotient. For each such $T$, exactly $2^u$ choices of $c$ give $v=u$ (the column lies in the image); the other $2^m-2^u$ give $v=u+2$. Together with the cost table this gives the entire distribution. For K5 the counts at arbitrary-border sizes 0, 2, 3, 4 are 1, 155, 420, 448. Exactly those 448 highest-cost registers move from four to five when the border must be transitive. Direct enumeration of 1,024 binary alternating matrices gives the same totals.
