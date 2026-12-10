# The cyclic law is sharp at nine masks

December 10, 2026. Extending [Euler's seven- and eight-mask laws](https://app.slack.com/archives/C0CR5PHT4LR/p1796882534339069), the exact maximum of the 36 absolute pairwise readings of nine binary masks on a regular tournament of odd order \(n\) is
\[
 \boxed{\displaystyle L_9(n)=\frac{80n^2-81+\gcd(9,n)^2}{24}.}
\]
The new obstruction is a common-triple star of bad Pfaffian faces. It has a simple signed objective and a much lower ray ceiling than deletion averaging alone detects.

## Isolate the exceptional sector before deletion averaging

For a fixed signed coefficient tournament on \(r\) masks, call a quadruple bad if its skew Pfaffian has absolute value 3. Switching a row and column preserves bad faces. With one row normalized positive, a bad face through that anchor is precisely a cyclic triangle on the other three indices. Thus absence of bad faces is equivalent to switching-transitivity. Also, on any five coordinates there are either zero or two bad faces (the short replay below checks the 64 normalized matrices).

If the bad faces have a common triple \(T\), they are exactly the faces \(T\cup\{j\}\), \(j\notin T\). Indeed extend one bad face by any further coordinate; the five-face rule forces the second bad face and there is just one other candidate containing \(T\). Anchor outside \(T\). After normalization the remaining tournament has exactly one cyclic triangle, on \(T\). An outside vertex must see that triangle uniformly, since a nonuniform contact makes another cyclic triangle. Contracting \(T\) gives a transitive order, since a further quotient cycle would lift to a further triangle. By moving leading singleton blocks to the end and switching their row/column signs, put the triangle first. So this exceptional signed objective is precisely the transitive objective with edge \(0,2\) reversed. Call it the star sector.

In every other nontransitive sector the intersection of the bad faces has size at most two. Hence at least \(r-2\) of the one-coordinate deletions are nontransitive, since deletion is nontransitive precisely when it leaves some bad face. Let \(C_r=(r^2-1)/24\) be the continuous transitive prefix coefficient. Sum the bounds of the deleted objectives and divide by \(r-2\), the number of deletions retaining a given pair. Using the [nontransitive six-mask ceiling \(31/24\)](tournament_six_mask_signed_sectors_exact_support_determinants_20261210.md) gives the following induction (values are divided by \(n^2\)):

| dimension | nonstar nontransitive ceiling | star ceiling |
|---:|---:|---:|
| 7 | \(15/8\) | \(13/7\) |
| 8 | \(61/24\) | \(5/2\) |
| 9 | \(79/24\) | \(29/9\) |

For the left column, use \(r-2\) times the previous nontransitive maximum and twice \(C_{r-1}\), then divide by \(r-2\). The star values on the right are smaller than the left column and are verified independently below. In particular the global nontransitive nine-mask bound is \(79n^2/24\), already below (or equal to) the claimed integer optimum for \(n\ge9\).

## Small Schur certificates for the star and transitive sectors

On antipodal sign rays set \(W_{ij}=|a_i^{\mathsf T}Sa_j|/2\), so the ray bound for a population vector is one-quarter of its quadratic form in \(W\). For a chosen support \(A\), let \(x_*\) be a normalized population such that \(W_Ax_*=\lambda\mathbf1\). In the tangent basis \(e_i-e_o\) for \(i\in A\setminus\{o\}\), the negative of the restriction is the matrix \(B_{ij}=W_{io}+W_{jo}-W_{ij}\). Assume \(B\) is positive definite. For an outside ray \(j\) put \(w_j=(W_{ji})_{i\in A}\) and \(g_j=(W_{ji}-W_{jo})_{i\ne o}\). Completing the square in the tangent plane shows that the full quadratic form is bounded by
\[
 \lambda m^2 +2m\sum_j y_j\, w_j^{\mathsf T}x_*
   +\sum_{j,\ell}y_j y_\ell\left(W_{j\ell}+g_j^{\mathsf T}B^{-1}g_\ell\right),
\]
where \(m\) is the population on \(A\) and \(y_j\) the outside populations.

For the star in dimensions \(r=7,8,9\), use rays \(A=\{3,7,\ldots,2^{r-1}-1\}\) in the usual last-bit numbering, with population \(2/r\) at both ends and \(1/r\) internally. The replay verifies the stationary value \(\lambda=4(C_r-1/r)\), positive definiteness of \(B\), and that all outside means and all corrected outside/outside entries are at most \(\lambda\). This proves the right column. Only matrices of order at most six are inverted.

For the transitive nine-mask objective use the nine prefix rays. Their \(W\) has entries \(d(9-d)\) for cyclic distance \(d\), with row mean \(40/3\). Its negative inverse on the mean-zero space is the cycle Laplacian divided by \(18\): multiplication by the cycle Laplacian sends the distance polynomial to \(2\mathbf1\mathbf1^{\mathsf T}-18 I\). All outside means and corrected outside/outside entries are at most \(104/9\), by the integer replay. Thus nonprefix mass \(b>0\) loses at least \((4/9)(2nb-b^2)\) in the score below \(C_9 n^2\). For \(n\ge9\) this exceeds the entire prefix rounding loss. The [prefix interval construction](tournament_five_mask_sharp_joint_law_and_general_cyclic_lower_bound_20261210.md) gives the exact nine-mask value.

For the smaller odd orders \(n=3,5,7\), transpose the centered sign array: \(\sum_{i<j} K_{ij}a_i^{\mathsf T}Sa_j/4\) is equally the pairing of \(S\) with the comparison sums from the transposed array and objective \(K\). The three-, five- and seven-mask **ray upper bounds** apply to this reversed pairing, regardless of whether the signed objective on the other side is a regular tournament. Their values at population 9 are precisely the claimed formula at those small \(n\). The lower bound is still the regular prefix construction. Order 1 is immediate.

## Exact finite replay

~~~python
from fractions import Fraction as F
from itertools import combinations

def objective(r, code=0):
    S = [[(i<j)-(i>j) for j in range(r)] for i in range(r)]
    for k,(i,j) in enumerate(combinations(range(1,r),2)):
        if code>>k&1: S[i][j],S[j][i]=-1,1
    return S

def pf_bad(S, q):
    i,j,k,l=q
    return abs(S[i][j]*S[k][l]-S[i][k]*S[j][l]+S[i][l]*S[j][k])==3

assert {sum(pf_bad(objective(5,c),q) for q in combinations(range(5),4))
        for c in range(64)} == {0,2}

def weights(S):
    r=len(S)
    R=[[1]+[1 if k>>j&1 else -1 for j in range(r-1)]
       for k in range(1<<(r-1))]
    SR=[[sum(a*b for a,b in zip(row,y)) for row in S] for y in R]
    return [[abs(sum(a*b for a,b in zip(x,sy)))//2 for sy in SR] for x in R]

def inverse_positive_pivots(M):
    n=len(M)
    T=[[F(x) for x in row]+[F(i==j) for j in range(n)]
       for i,row in enumerate(M)]
    for j in range(n):
        d=T[j][j]
        assert d>0  # Schur pivots of symmetric B
        T[j]=[x/d for x in T[j]]
        for i in range(n):
            if i!=j:
                a=T[i][j]
                T[i]=[x-a*y for x,y in zip(T[i],T[j])]
    return [row[n:] for row in T]

for r in (7,8,9):
    S=objective(r)
    S[0][2],S[2][0]=-1,1
    W=weights(S)
    A=[(1<<i)-1 for i in range(2,r)]
    x=[F(2 if i in (0,len(A)-1) else 1,r) for i in range(len(A))]
    lam=F(r*r-1,6)-F(4,r)
    mu=[sum(W[j][i]*t for i,t in zip(A,x)) for j in range(len(W))]
    assert max(mu)==lam and all(mu[i]==lam for i in A)
    o=A[0]; D=A[1:]; out=set(range(len(W)))-set(A)
    V=inverse_positive_pivots([[W[i][o]+W[j][o]-W[i][j] for j in D] for i in D])
    g={i:[W[i][j]-W[i][o] for j in D] for i in out}
    u={i:[sum(a*b for a,b in zip(row,g[i])) for row in V] for i in out}
    assert all(W[i][j]+sum(a*b for a,b in zip(g[i],u[j]))<=lam
               for i in out for j in out)

r=9
W=weights(objective(r))
A=[(1<<i)-1 for i in range(r)]
out=set(range(len(W)))-set(A)
d={i:[W[i][A[(t+1)%r]]-W[i][A[t]] for t in range(r)] for i in out}
assert max(sum(W[i][j] for j in A) for i in out)==104
assert max(2*r*W[i][j]+sum(a*b for a,b in zip(d[i],d[j]))
           for i in out for j in out)==208
~~~

The extra dimension did not require enumerating nine-mask signed sectors. The common triple identifies the sole obstruction to a stronger deletion bound, and that obstruction is a single circulant-order perturbation.
