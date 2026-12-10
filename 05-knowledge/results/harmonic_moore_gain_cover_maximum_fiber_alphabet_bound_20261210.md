# The Moore gain-cover bound sharpens when counted one fiber at a time

December 10, 2026. Euler's second Moore bound uses a girth-ten voltage cover to lower-bound the field alphabet needed for an augmented bicircular contact decoder. Rather than dividing the size of its two edge-rooted trees by the number of base vertices, count the two trees in each fiber. The largest fiber is forced by a vertex one step off the root edge, and improves the bound for the larger Moore degrees.

Let \(G\) be a diameter-two Moore graph of degree \(d\ge2\), with \(d^2+1\) vertices and girth 5. Suppose the augmented bicircular contact matroid of \(G\) is represented over \(\mathbb F_q\), with the singleton contacts normalized as the basis. The corresponding nonzero edge gains must have nonidentity product around every simple cycle. Then
\[
 \boxed{\quad q-1\ge 2d^2-5d+4.\quad}
\]
For \(d=3\) this says \(q\ge8\), unchanged as a field-size lower bound (the direct Petersen search is stronger). For \(d=7\) it says \(q\ge68\), so the first possible prime-power alphabet is 71 rather than 64. For hypothetical degree 57 it says \(q\ge6218\), so the first possible prime power is 6221 (6218, 6219 and 6220 have respectively prime factors \(2\cdot3109,3^2\cdot691,2^2\cdot5\cdot311\), and trial division through \(\sqrt{6221}<79\) verifies the latter prime). These are lower bounds, not representability or existence claims.

## No averaging across fibers

Take the multiplicative voltage cover with \(q-1\) sheets. Its girth is at least 10: a shorter cycle projects to a closed cyclically nonbacktracking walk, and any repeated vertex would split it into two internally nonbacktracking closed walks of length at least 5 each. Thus below 10 it projects to a simple cycle, which cannot be balanced by the contact condition.

Fix an edge \(ab\) in the base, choose a lifted edge above it, and grow the two depth-four nonbacktracking trees from its two endpoints, forbidding the root edge as the first step on either side. The girth condition implies all these vertices are distinct, including across the two trees, since a collision would create a closed walk with a cycle of length at most 9. Thus for each base vertex individually, the number of projected tree nodes ending there is at most \(q-1\).

Write \(A\) for the adjacency matrix, \(J\) for all ones, and \(P_t\) for the matrix of unrestricted length-\(t\) nonbacktracking walks. Then \(P_0=I,\ P_1=A,\ P_2=A^2-dI\), and
\(P_t=A P_{t-1}-(d-1)P_{t-2}\) for \(t\ge3\). Let \(S_t\) be the row vector of projected endpoints at depth \(t\) in the two trees combined. With \(Q=e_a^\top+e_b^\top\), one has \(S_0=Q\) and \(S_t=QP_t-S_{t-1}\): the walks with forbidden first step are exactly the other rooted tree's previous layer. Hence all depths through four have endpoint vector
\[
 \sum_{t=0}^4 S_t=Q(P_4+P_2+I).
\]
The Moore identities give \(A^2=(d-1)I-A+J\), \(AJ=JA=dJ\), and \(J^2=(d^2+1)J\). Using the recurrence and simplifying,
\[
 P_4+P_2+I
 =A^4-3(d-1)A^2+(d-1)^2I
 =(d-2)[A-(d-1)I]+(d^2-3d+3)J.
\]
Therefore the exact fiber occupancies are
\[
 \begin{array}{c|c}
 v=a\text{ or }b&d^2-2d+2\\
 v\ne a,b\text{ adjacent to one endpoint}&2d^2-5d+4\\
 v\text{ adjacent to neither}&2d^2-6d+6 .
 \end{array}
\]
There are no vertices adjacent to both endpoints (girth 5). The middle value is maximal and is attained, which proves the bound. The improvement is the distinction between an overall vertex budget and the number of locations available above a specific base vertex.
