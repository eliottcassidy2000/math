# Five masks have a sharp joint law; a cyclic construction works in every dimension

December 10, 2026. Following the [three-mask cube law](tournament_three_binary_masks_cube_sharp_joint_bounds_20261210.md) and [Euler's sharp four-mask law](https://app.slack.com/archives/C0CR5PHT4LR/p1796882235465859), let \(L_r(n)\) be the maximum sum of the absolute values of the \(\binom r2\) pairwise skew readings of \(r\) binary masks in a regular order-\(n\) tournament, \(n\) odd. Then
\[
 \boxed{L_5(n)=n^2-\mathbf1_{5\nmid n}.}
\]
More generally, for \(g=\gcd(r,n)\),
\[
 \boxed{\displaystyle L_r(n)\ \ge\
   \frac{(r^2-1)n^2-r^2+g^2}{24}.}
\]
This bound matches the exact laws for \(r=2,3,4,5\). It is not asserted as an upper bound for higher \(r\).

## The prefix-ray construction and its exact discrete optimum

Center all masks. For any normalized sign objective use a skew sign matrix \(S\) on the \(r\) mask indices; the contribution of an unordered comparison between signed rays represented by \(a,b\in\{\pm1\}^r\) is at most \(|a^{\mathsf T}Sb|/4\). Take \(S\) to be transitive, with positive signs above the diagonal. Use the \(r\) prefix rays: ray \(i\), \(0\le i<r\), has its first \(i\) entries \(+1\) and the rest \(-1\). (Using first-coordinate \(+1\) representatives instead, these are the analogous \(r\) prefixes of positive entries.) The unsigned ray weights for two indices separated by \(d\) are \(d(r-d)/2\), with maximizing reference seams all forward in the prefix order. Indeed the sign changes are on \(d\) consecutive coordinates, and each pair consisting of one changed and one unchanged coordinate contributes \(2\) to the unscaled determinant in the same direction.

Give each ray an integral population \(x_i\). In the ray order assign alternating excesses \(+1,-1,+1,\ldots\) of plus over minus to odd populations, and excess zero to even populations. The number of odd populations is odd. Orient each cross comparison as the reference seam if the antipodal signs agree, and reverse it otherwise. In an odd ray the external skew row sums vanish, since the excesses strictly before and after it agree. In an even ray the external skews are split between \(+1,-1\). Regular or near-regular internal tournaments respectively complete the board, so every edge attains the weighted ray signal simultaneously.

For cyclic intervals of length \(t\) on the ray indices, write \(X_{i,t}\) for their population. The objective on prefix rays can be rewritten
\[
 \sum_{i<j}\frac{d(i,j)(r-d(i,j))}{2}x_ix_j
 =\frac14\sum_{t=1}^{r-1}\sum_i X_{i,t}(n-X_{i,t}).
\]
Indeed two sites a circular distance \(d\) apart are separated by exactly \(2d(r-d)\) oriented intervals over all lengths, by placing one boundary on each intervening arc of the circle. For each \(t\), the \(r\) interval sums total \(tn\), so the expression is maximized when those sums differ by at most one. This is simultaneously attainable for every \(t\) using the periodic floor differences \(x_i=\lfloor (i+1)n/r\rfloor-\lfloor in/r\rfloor\). If \(s_t=tn\bmod r\), rounding from the continuous value at length \(t\) costs \(s_t(r-s_t)/(4r)\). Summing the continuous values gives \((r^2-1)n^2/24\); the residues are the multiples of \(g\), each occurring \(g\) times if the zero term is included, and the total rounding cost is \((r^2-g^2)/24\). Thus the bound is the **exact** maximum on this ray family, for any dimension.

## Why no other sign objective or ray population beats it for five masks

Complementing selected masks multiplies corresponding rows and columns of the sign objective by \(-1\). Normalize its first row positive, leaving six signs on the other four indices; up to further signed permutations the 64 possibilities split into two orbits, of sizes 24 and 40. Representatives are the transitive objective and the objective obtained from it by reversing pair \(1,3\) (indices start at 0). A finite replay of this classification and the weight facts below is given at the end.

Number the 16 possible rays by the sign bits of the last four coordinates, taking first coordinate positive. In the transitive case the five prefix rays \(0,1,3,7,15\) are the active set. The exact maximum on them was just computed: \(n^2\) if \(5\mid n\), otherwise \(n^2-1\). All weights within the complement are at most \(1\), and all cross weights at most \(2\). If \(b\ge1\) vertices are outside the active set, the full objective is at most \((n-b)^2+2b(n-b)+b^2/2=n^2-b^2/2\). The real reading is an integer; this gives at most \(n^2-1\) whenever an inactive ray is occupied.

In the other sign type every weight is at most 2 except one edge of weight 3 (between rays 0 and 7). Hence for any populations its total is bounded by
\[
 n^2-\sum_i x_i^2+x_0x_7\le n^2-1
\]
for \(n\ge1\) and integral populations. These estimates prove the exact upper bound in all cases; the prefix construction already attains it.

## Short finite replay

~~~python
from itertools import permutations
pairs = [(i,j) for i in range(1,5) for j in range(i+1,5)]

def matrix(code):
    S = [[0 if i==j else (1 if i<j else -1) for j in range(5)]
         for i in range(5)]
    for k,(i,j) in enumerate(pairs):
        if code>>k&1:
            S[i][j],S[j][i] = -1,1
    return S

def orbit(S):
    return {sum((S[p[i]][p[j]]*S[p[0]][p[i]]*S[p[0]][p[j]] < 0)<<k
                for k,(i,j) in enumerate(pairs))
            for p in permutations(range(5))}

O0,O2 = orbit(matrix(0)),orbit(matrix(2))
assert (len(O0),len(O2))==(24,40) and not (O0 & O2)
rays = [[1]+[1 if a>>i&1 else -1 for i in range(4)] for a in range(16)]
def weights(S):
    return [[abs(sum(x[i]*S[i][j]*y[j] for i in range(5) for j in range(5)))//4
             for y in rays] for x in rays]
A = {0,1,3,7,15}
W = weights(matrix(0))
assert all(W[i][j] <= 1 for i in range(16) if i not in A
           for j in range(16) if j not in A)
assert all(W[i][j] <= 2 for i in A for j in range(16) if j not in A)
W = weights(matrix(2))
assert W[0][7]==3
assert all(W[i][j] <= 2 for i in range(16) for j in range(i+1,16) if (i,j)!=(0,7))
~~~

This gives a concrete recurring sequence: the square, cube, four-mask and five-mask extrema are all realized by the same cyclic interval-balancing scheme on prefix rays, even though the upper bound must exclude different rival sign objectives.
