# At eleven masks, only empty-intersection sign sectors remain

December 10, 2026. The [odd-necklace classification](common_single_anchor_pfaffian_odd_necklace_classification_20261210.md) and [Euler's two-copy prefix calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796883011097929) suggest eliminating one anchor sign. There is a different elimination that is an upper bound on **all tail rays**, not only the prefix rays. It excludes the entire anchored nontransitive sector at eleven masks.

For odd \(n\ge11\), every signed objective with a nonempty intersection of bad Pfaffian faces has ray ceiling at most
\[
 \frac{1621}{330}n^2,
\]
strictly below the regular cyclic construction \((120n^2-121+\gcd(11,n)^2)/24\). For a strict common-single objective the sharper bound from this certificate is \((3402/715)n^2\). These are upper bounds, not claimed sharp within those sectors. The transitive sector is also exact at eleven. Thus an improvement on the cyclic construction would require bad faces with **empty** intersection. The result does not resolve whether such an improvement exists.

## Symmetrize one real variable instead of choosing the anchor signs

Choose an anchor belonging to every bad face, so the objective on the remaining \(m=r-1\) coordinates is switching-transitive. Write \(w\) for the anchor word on its transitive remainder. Orient the representatives \(b\in\{\pm1\}^m\) of the tail rays arbitrarily and write \(g_b=w\cdot b\). The full rays over a given \(b\) can be represented by \((s,b)\), \(s=\pm1\). For a flag pair \((s,b),(t,c)\) its \(W\)-weight, in the convention \(W=|a^{\mathsf T}Sa'|/2\), is
\[
 \tfrac12|b^{\mathsf T}S_{\rm tail}c+s g_c-t g_b|
 \ \le\ W^{\rm tail}_{bc}+\tfrac12|t g_c-s g_b|.
\]

Normalize ray populations to a probability distribution. If \(X=s g_b\) for a random full ray, the expected second term is half \(\mathbb E|X-X'|\) for an independent copy. Replacing the law of \(X\) by the average of its law and its reflection cannot decrease that expectation. Indeed \(\mathbb E|X-X'|=2\int F(z)(1-F(z))\,dz\) for the cumulative distribution function \(F\); the integrand is concave in \(F\), and reflection preserves the integral. Given magnitudes \(a,b\), two independent fair antipodal signs have expected absolute difference \((|a-b|+a+b)/2=\max(a,b)\). Therefore the entire upper quadratic, after aggregating the two flags for each tail ray, is the one with entry
\[
 \boxed{U_{bc}=W^{\rm tail}_{bc}+\tfrac12\max(|g_b|,|g_c|).}
\]
The signed tournament reading is at most one-quarter of this normalized quadratic times \(n^2\). The relaxation is global and applies to any anchor word and any dimension. It uses the independence of the two vertex samples; it is not a per-edge inequality replacing the absolute difference by the maximum.

## Exact replay of the remaining small matrices

At eleven there are 33 nontransitive anchor bracelets when necklaces with extra common coordinates are included: 29 strict common-single, three common-pair and one common-triple. The following certificate bounds \(U\) on all 512 tail rays for each representative. Complete the square on the ten tail prefix populations. For base prefix \(o\) and other prefix indices \(D\), put \(B_{ij}=U_{io}+U_{jo}-U_{ij}-U_{oo}\) on \(D\), \(b_i=U_{io}-U_{oo}\), and \(g_{j,i}=U_{ji}-U_{jo}\). If \(d=\det B>0\) and \(J=\operatorname{adj}B\), the three bounds for the prefix mean, prefix/outside coefficient, and corrected outside/outside entry are obtained by taking the maxima of
\[
 U_{oo}+b^{\mathsf T}Jb/d,\qquad
 U_{jo}+g_j^{\mathsf T}Jb/d,\qquad
 U_{j\ell}+g_j^{\mathsf T}Jg_\ell/d .
\]
This is valid without restricting the completed-square center to nonnegative populations. If each of the three coefficients is at most \(L\), their contribution with prefix mass \(p\) and outside mass \(q\) is at most \(L(p+q)^2\). Positivity of the successive determinants proves the required positive definiteness. All entries are integers at \(m=10\), so the replay uses exact rationals with no numerical exclusion.

~~~python
from fractions import Fraction as F
from itertools import combinations

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def rays(m):
    return [[1]+[1 if i>>j&1 else -1 for j in range(m-1)]
            for i in range(1<<(m-1))]
def wt(R):
    m=len(R[0])
    SR=[[sum(y[i+1:])-sum(y[:i]) for i in range(m)] for y in R]
    return [[abs(dot(x,u))//2 for u in SR] for x in R]

def adj_positive(B):
    d,J=1,[]
    for k in range(len(B)):
        w=B[k][:k]
        g=[dot(row,w) for row in J]
        e=B[k][k]*d-dot(w,g)
        assert e>0
        J=[[(e*x+g[i]*g[j])//d for j,x in enumerate(row)]+[-g[i]]
           for i,row in enumerate(J)]+[[-x for x in g]+[d]]
        d=e
    return d,J

m=10
R=rays(m)
W=wt(R)
A=[(1<<i)-1 for i in range(m)]
o=A[0]; D=A[1:]; O=sorted(set(range(len(R)))-set(A))
leaders=[0,0,0,0]
bounds=[F(0) for _ in range(4)]
for j in (3,5,7,9):
    for P in combinations(range(m),j):
        gaps=[(P[(i+1)%j]-P[i])%m for i in range(j)]
        e=tuple(int(i in P) for i in range(m))
        rev=e[::-1]
        if e!=min(a[k:]+a[:k] for a in (e,rev) for k in range(m)):
            continue
        core=1+sum(h==1 for h in gaps) if j==3 else 1
        w=[1]
        for bit in e[:-1]:
            w.append(-w[-1] if bit else w[-1])
        h=[abs(dot(w,b)) for b in R]
        U=[[W[i][j]+max(a,b)//2 for j,b in enumerate(h)]
           for i,a in enumerate(h)]
        d,J=adj_positive([[U[i][o]+U[j][o]-U[i][j]-U[o][o] for j in D]
                          for i in D])
        b=[U[i][o]-U[o][o] for i in D]
        u=[dot(row,b) for row in J]
        G={i:[U[i][j]-U[i][o] for j in D] for i in O}
        V={i:[dot(row,G[i]) for row in J] for i in O}
        value=max(U[o][o]*d+dot(b,u),
                  max(U[i][o]*d+dot(G[i],u) for i in O),
                  max(U[i][j]*d+dot(G[i],V[j]) for i in O for j in O))
        leaders[core]+=1
        bounds[core]=max(bounds[core],F(value,d))
assert leaders==[0,29,3,1]
assert bounds==[0,F(13608,715),F(2131,110),F(3242,165)]
~~~

## The transitive sector at eleven

For completeness the earlier cycle-Laplacian Schur test also works directly on the eleven prefix rays. Their \(W\) row mean is \(20\). If \(\Delta w_i\) takes cyclic differences along the prefix coordinates, the maximum outside row sum is \(200\) and the maximum of \(22W_{ij}+\Delta w_i\cdot\Delta w_j\) over outside \(i,j\) is \(400\):
~~~python
r=11
W=wt(rays(r))
A=[(1<<i)-1 for i in range(r)]
O=sorted(set(range(len(W)))-set(A))
D={i:[W[i][A[(t+1)%r]]-W[i][A[t]] for t in range(r)] for i in O}
assert max(sum(W[i][j] for j in A) for i in O)==200
assert max(2*r*W[i][j]+dot(D[i],D[j]) for i in O for j in O)==400
~~~
The upper quadratic has prefix coefficient \(20\) and all other coefficients at most \(200/11\), by the cycle-Laplacian inverse. Thus \(h>0\) nonprefix vertices cost at least \(5(2nh-h^2)/11\) in score, which exceeds the cyclic rounding loss for \(n\ge11\). On the prefix rays the [interval-balancing formula](tournament_five_mask_sharp_joint_law_and_general_cyclic_lower_bound_20261210.md) is exact. For smaller odd orders, the already proved dimensions through nine and transposition give the full formula, regardless of the eleven-coordinate sign sector.

The gain is not from guessing which rays any anchor optimum uses. A symmetric one-dimensional cut energy bounds all choices at the anchor, and the remaining ten-coordinate certificate only handles the aggregated tail.
