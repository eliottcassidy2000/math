# The sharp linear missing-rectangle charge for a uniform pentagon break

For a nonnegative neighborhood vector \(a=(a_0,\ldots,a_4)\in[0,1]^5\), put \(A=\sum a_i,\ Q=\sum_i a_i a_{i+1}\), and let
\[
         F(a)=\frac15\sum_i\min(a_i+a_{i+2}, A-a_i-a_{i+2})
\]
be the normalized expected attachment cost for the best color under a uniform pentagon break. If no nonconsecutive pair of entries are both \(>1/2\), then
\[
                         F(a)\le \frac15+\frac85Q.       \tag{1}
\]
The coefficient \(8/5\) is optimal, even only as \(Q\downarrow0\). This sharpens the [\(18/5\) linear bound](https://github.com/eliottcassidy2000/math/commit/55999cf8) for this one-vertex functional. It is separate from [randomized strategies that also couple outside edges](https://github.com/eliottcassidy2000/math/commit/5e0f5c897341f6e7c49febd2a3515634cbed82b9): a best individual color need not have the right marginal for those arguments.

## Large maximum: an elementary bound

Let \(M=\max_i a_i\). Suppose \(M\ge1/2\), let \(u\) sum the two entries adjacent to the maximizer, and let \(c,d\) be its two nonadjacent entries. They are consecutive to each other. Also \(c,d\le1/2\) by the hypothesis (or by maximality when \(M=1/2\)). Choosing the color opposite the maximizing site for every break gives \(5F\le4u+2(c+d)\). Now \(4u\le8Mu\) and
\[
                2(c+d)-1\le4cd
                      \quad\text{by }(1-2c)(1-2d)\ge0.
\]
Thus \(5F-1\le8(Mu+cd)\le8Q\).

## Smaller maximum: three exact quadratic checks

Set \(y=2a\in[0,1]^5\), \(Y=\sum y_i\), \(P_i=y_i+y_{i+2}\), and \(H(y)=\sum_i\min(P_i,Y-P_i)\). The desired inequality is \(2+4\sum_i y_i y_{i+1}-H(y)\ge0\). Mark the pairs with \(P_i>Y/2\). Two such pairs cannot be disjoint, and the five pairs are the edges of another five-cycle, so there are at most two; if two, they meet at a vertex. Ties can use either branch. By dihedral symmetry, it suffices to check the closed cells with mark lists \(\varnothing,\{0\},\{0,3\}\).

Here is the exact certificate. Use \(H(y)=l^{\mathsf T}y\) on each cell and \(B_{i,i+1}=B_{i+1,i}=4\) with all other entries zero, indices modulo five. The objective is \(q(y)=2+\tfrac12y^{\mathsf T}By-l^{\mathsf T}y\). Each cell uses the ten cube inequalities and five branch inequalities \(2P_i\le Y\) or \(2P_i\ge Y\). Write these 15 inequalities as \(Ry\le d\).

Enumerate subsets \(I\) of at most five constraints, solve the displayed stationary system when it is nonsingular, and test feasibility:
\[
 \begin{pmatrix}B&R_I^{\mathsf T}\\R_I&0\end{pmatrix}
 \binom{y}{\mu}=\binom{l}{d_I}.
\]
No sign check on \(\mu\) is needed for a lower-bound certificate; feasible nonminimum solutions only enlarge the tested list. Why it suffices: choose a minimizer of \(q\) on a face of least possible dimension among all minimizers. At its relative interior the tangent derivatives vanish. Choose independent tight rows spanning the face normals. If the resulting stationary matrix is singular, a null vector has a nonzero tangent \(y\)-part (the tight rows were independent), and the quadratic is constant along that tangent line through the stationary point. Move along it to the boundary of the face, contradicting the least dimension. This also handles minima on lower-dimensional intersections and all ties.

Exact integer elimination gives the following table, counting repeated feasible points from different active sets:
\[
\begin{array}{c|c|r|r|r|c|l}
 \text{marks}&l&\text{systems}&\text{singular}&\text{feasible}
                  &\min q&\text{one minimizer}\\\hline
 \varnothing &(2,2,2,2,2)&4944&3190&1019&2/3&(1/3,0,1/3,1/3,1/3)\\
 \{0\}&(1,3,1,3,3)&4944&3190&748&0&(1,0,1,0,0)\\
 \{0,3\}&(0,4,2,2,4)&4944&3190&614&0&(1,0,1,0,0)
\end{array}
\]
Replay with exact rationals as follows:
```
for marks in [(), (0,), (0,3)]:
    B = 4 * adjacency_matrix_of_C5
    R,d = rows (e_i,1),(-e_i,0), for 0<=i<5
    l = zero_vector(5)
    for i in 0..4:
        p = e_i + e_((i+2) mod 5)
        eps = -1 if i in marks else 1
        append (eps*(2*p-ones),0) to R,d
        l += ones-p if i in marks else p
    for each subset I of {0,...,14} of size at most 5:
        K = block_matrix([[B,transpose(R[I])],[R[I],zero]])
        solve K*(y,mu) = concatenate(l,d[I]) over the rationals
        skip if singular or any row of R*y exceeds d
        record 2 + 4*sum(y[i]*y[(i+1) mod 5]) - dot(l,y)
```
For sharpness use \(a=(1/2+\epsilon,0,1/2,0,\epsilon/2)\), \(0<\epsilon<1/2\). It satisfies the no-rich condition, and \(5F=1+2\epsilon\), \(Q=(1/2+\epsilon)\epsilon/2\). Therefore \((F-1/5)/Q=4/[5(1/2+\epsilon)]\to8/5\).

## Concentrated missing edges

Take a triangle-free graph with five balanced independent core classes of size \(m\), edges only between consecutive core classes, \(D\) missing permitted core pairs, and \(b\) outside vertices none of which meets two nonadjacent classes in more than \(m/2\) neighbors each. For each outside vertex use its normalized neighborhood vector in (1). Triangles force its occupied adjacent rectangles to consist entirely of missing pairs, so \(m^2 Q(a)\le D\), even for defects concentrated at one vertex or in one slab. Under the uniform break the core loss is \(m^2-D/5\); Mantel bounds the entire outside-edge loss by \(b^2/4\). Thus a cut exists with loss at most
\[
        m^2-\frac D5+\frac{mb}5+\frac{8m}5\sum_x Q(a(x))+\frac{b^2}4
       \ \le\
        m^2+\frac{mb}5+\frac{b^2}4+
                          \left(\frac{8b}{5m}-\frac15\right)D .
\]
In particular the sharp \((5m+b)^2/25\) target holds throughout \(b\le m/2,\ D\le19m^2/240\), or throughout \(b\le 2m/3,\ D\le3m^2/65\). Subtract the target, use convexity in \(b\), and check endpoints; at \(b=0\) the missing-edge term is a credit. These regimes keep concentrated defects and do not prove general Erdős #23.
