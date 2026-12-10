# Exact six-mask clocks for sectors 2 and 40

December 10, 2026. Continuing the [signed-sector census](tournament_six_mask_signed_sectors_exact_support_determinants_20261210.md) and the [exact clocks in sectors 4 and 41](tournament_six_mask_signed_sectors_4_41_exact_integer_clocks_20261210.md), the actual regular-tournament optima for every odd order are
\[
 \boxed{\displaystyle H_2(n)=\frac{31n^2-31+16\,\mathbf1_{3\mid n}}{24},
 \qquad H_{40}(n)=\frac{9(n^2-1)}8.}
\]
Sector 2 has least period three in the successive-odd-order index; sector 40 has constant loss there. Both require an integer argument despite having known continuous ceilings.

Use the notation of the six-mask census: \(W_{ij}=|a_i^{\mathsf T}Sa_j|/2\) on the 32 rays, and the signed score is at most \(x^{\mathsf T}Wx/4\). Write \(Q=x^{\mathsf T}Wx\) for the following ray estimates. The standard normalized codes and last-bit ray numbering are retained.

## Sector 40: two main rays, but additional tight rays

Use main rays \(1,15\), whose contact has weight \(9\). The equally split continuous ceiling is \(Q/n^2=9/2\). For an outside ray \(i\), put \(s_i=W_{i,1}+W_{i,15}\) and \(g_i=W_{i,15}-W_{i,1}\). The finite weight check gives \(s_i\le9\), \(|g_i|=3\), and
\[
 W_{ij}+g_i g_j/18\le9/2
\]
for all outside rays. Its diagonal is exactly \(1/2\).

Let \(y_i\) be the outside populations, \(b=\sum_i y_i\), \(m=n-b\), and \(\Delta=x_{15}-x_1\). Completing the square in the main populations bounds the \(Q\)-deficit below by
\[
 \frac92 n^2-Q\ \ge\
 4\sum_i y_i^2+\frac92\left(\Delta-\frac{\sum_i g_i y_i}{9}\right)^2 .
\]
If \(b\ge2\), the first loss is at least 8. If \(b=1\), \(\Delta\) is even and the target difference is \(1/3\) or \(-1/3\), so the total loss is at least \(4+1/2\). If \(b=0\), \(\Delta\) is odd and gives the loss \(9/2\) directly. Hence the exact upper score is \(9(n^2-1)/8\). With two rays of populations \((n-1)/2,(n+1)/2\), the preferred seam attains it: give the odd ray antipodal excess one and the even ray excess zero, then balance internally by a regular and near-regular tournament, respectively. At \(n=1\) only one vertex is needed. The extra tight rays therefore do not remove the odd two-ray rounding loss.

## Sector 2: the first outside vertex must pay a compatible rounding loss

Use \(A=(0,7,15,31)\), with
\[
 W_A=\begin{pmatrix}0&9&8&5\\9&0&5&8\\8&5&0&5\\5&8&5&0\end{pmatrix},
 \qquad p=(2,2,1,1)/6,\qquad W_Ap=(31/6)\mathbf1 .
\]
The preferred ray orientation is transitive on \(A\), so every odd population there attains its signed ray score. For \(n=6k+1,6k+3,6k+5\), use respectively
\[
 (2k,2k,k,k+1),\quad(2k+1,2k+1,k,k+1),\quad(2k+1,2k+2,k+1,k+1).
\]
Substitution gives \(Q\)-deficits \(31/6,15/6,31/6\). At \(3\mid n\) this score is already the floor of the continuous ceiling.

For other orders, complete the square about the main support with base index 0 using the difference basis on the other three coordinates. The negative tangent matrix and its adjugate are
\[
 B=\begin{pmatrix}18&12&6\\12&16&8\\6&8&10\end{pmatrix},\qquad
 \operatorname{adj}B=\begin{pmatrix}96&-72&0\\-72&144&-72\\0&-72&144\end{pmatrix},
 \quad\det B=864 .
\]
Writing \(w_j=W_{j,A}\) and \(g_{j,i}=W_{j,i}-W_{j,0}\) for \(i\in A\setminus\{0\}\), the corrected outside entries \(W_{j\ell}+g_j^{\mathsf T}B^{-1}g_\ell\) are at most \(31/6\); their diagonals are at least \(8/3\) **below** \(31/6\). The outside means \(w_j\cdot p\) are also at most \(31/6\). Only rays 1 through 6 have equality in that last bound, with corrected diagonal loss exactly 4. Every other outside mean loses at least \(5/3\).

Thus outside mass at least two loses at least \(16/3>31/6\) in \(Q\) by the diagonal terms alone. With one outside vertex on a nontight ray and \(n\ge3\), the loss is at least \(2(n-1)(5/3)+8/3>31/6\). For one tight outside vertex the remaining four coordinates are centered at
\[
 (n-1)p+\xi,\qquad
 6\xi=(-2,0,1,1)\ \text{or}\ (0,-2,1,1),
\]
as follows by multiplying \(g_j\) by \(B^{-1}\) in the difference basis. The fixed outside loss is 4, but the required residue of the integer near that shifted center loses at least a further \(7/6\). With no outside vertex, center instead at \(np\); the necessary integer loss is \(31/6\). The residue calculation is below. This proves the stated optimum for \(n\equiv1,5\bmod6\); order one is trivial.

## Exact checks

The code below uses \(W\) as computed by the linked six-mask census for each code. The correction terms can be checked using the displayed integral adjugate before dividing by 864. For the last residue table, write \(e=6(x-x_{\rm center})\), so the residual loss is \(-e^{\mathsf T}W_Ae/36\). The form \(-W_A\) dominates the identity on the tangent plane: in the difference basis, the leading minors of \(B-(I+\mathbf1\mathbf1^{\mathsf T})\) are \(16,103,460\). Hence any better error than the exhibited \(E\) has every coordinate within \(\sqrt E\).

~~~python
from itertools import product
from math import isqrt

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def weights(code):
    r=6
    from itertools import combinations
    S=[[(i<j)-(i>j) for j in range(r)] for i in range(r)]
    for k,(i,j) in enumerate(combinations(range(1,r),2)):
        if code>>k&1: S[i][j],S[j][i]=-1,1
    R=[[1]+[1 if i>>j&1 else -1 for j in range(r-1)] for i in range(32)]
    SR=[[dot(row,y) for row in S] for y in R]
    return [[abs(dot(x,u))//2 for u in SR] for x in R]

W=weights(40); O=[i for i in range(32) if i not in (1,15)]
g={i:W[i][15]-W[i][1] for i in O}
assert all(W[i][1]+W[i][15]<=9 and abs(g[i])==3 for i in O)
assert max(18*W[i][j]+g[i]*g[j] for i in O for j in O)==81

W=weights(2); A=[0,7,15,31]; T=A[1:]
O=[i for i in range(32) if i not in A]
J=[[96,-72,0],[-72,144,-72],[0,-72,144]]
g={i:[W[i][j]-W[i][0] for j in T] for i in O}
v={i:[dot(row,g[i]) for row in J] for i in O}
mean={i:dot([W[i][j] for j in A],[2,2,1,1]) for i in O}
assert [i for i in O if mean[i]==31]==list(range(1,7))
assert all(z==31 or z<=21 for z in mean.values())
C=lambda i,j:864*W[i][j]+dot(g[i],v[j])
assert max(C(i,j) for i in O for j in O)==31*144
assert all(C(i,i)<= (31-16)*144 for i in O)
assert all(C(i,i)==(31-24)*144 for i in range(1,7))
for i in range(1,7):
    assert all(t%144==0 for t in v[i])
    w=[t//144 for t in v[i]]
    assert [-sum(w)]+w in ([-2,0,1,1],[0,-2,1,1])

P=[[W[i][j] for j in A] for i in A]
for n in (1,5):  # residues modulo six
    for u,s,E in [(0,[0,0,0,0],186),
                  (1,[-2,0,1,1],42),
                  (1,[0,-2,1,1],42)]:
        a=[(n-u)*p+t for p,t in zip([2,2,1,1],s)]
        vals=[[z for z in range(-isqrt(E),isqrt(E)+1) if (z+t)%6==0] for t in a]
        ans=E
        for x in product(*vals[:3]):
            y=-sum(x)
            if y in vals[3]:
                e=(*x,y)
                ans=min(ans,-sum(e[i]*P[i][j]*e[j] for i in range(4) for j in range(4)))
        assert ans==E
~~~

The residue checks explain why tight outside rays are not a loophole even when the continuous first variation is zero: the extra ray shifts the main populations to a different residual lattice class, and that shift still exacts the missing cost.
