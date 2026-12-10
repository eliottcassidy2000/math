# Ten masks: the common-pair Pfaffian obstruction is a cut

Extending [the sharp nine-mask law and common-triple sector](tournament_nine_mask_sharp_law_and_common_triple_pfaffian_star_20261210.md), the exact joint absolute signal for ten binary masks on a regular tournament of odd order \(n\) is
\[
 \boxed{L_{10}(n)=\frac{99n^2-100+\gcd(10,n)^2}{24}.}
\]
The new case is when all bad Pfaffian quadruples share **two**, rather than three, coordinates. Their remaining pairs are exactly the edges of a cut. This lets the induction track just the two cut sizes instead of enumerating ten-mask signed tournaments.

## The common-pair cut and its deletion recursion

Use the terminology of the nine-mask theorem: a Pfaffian-three quadruple is bad, and each five-set contains either zero or two bad four-sets. If all bad four-sets contain a fixed pair \(\{a,b\}\), put an edge \(ij\) on the remaining coordinates exactly when \(abij\) is bad. Every triangle in this edge graph has even edge count, by applying the five-set law to \(a,b,i,j,k\). Fix a reference vertex and declare the side of any other vertex by its edge to the reference. The even condition says all edges are precisely those between the two sides. Write their nonzero sizes as \(s,t\), \(s+t=r-2\).

This description also gives a normal form for the objective. Normalize \(a\) as a source. The remaining vertices other than \(b\) have no cyclic triple, so are transitively ordered. A cyclic triple using \(b\) has an earlier vertex in its out-neighbors and a later vertex in its in-neighbors. All cross-cut pairs must work this way. Thus the two sides are the out- and in-neighbors of \(b\), with the entire out-side preceding the in-side. The resulting tournament is a cyclic triple of transitive blocks of sizes \(1,s,t\), together with the initial source \(a\). If \(s=1\) or \(t=1\), this is the common-triple sector already isolated at nine masks.

Let \(C_r=(r^2-1)/24\), and write \(C_r-\delta_r(s,t)\) for a certified upper coefficient in that sector. Deleting either member of the common pair gives a transitive restriction; the other deletions simply decrease the corresponding cut side. Where both sizes exceed one,
\[
 \delta_r(s,t)\ \ge\
 \frac{s\,\delta_{r-1}(s-1,t)+t\,\delta_{r-1}(s,t-1)}{r-2}
 -\frac1{24}.
\]
This is deletion averaging: every pair of probes is counted \(r-2\) times, and \(rC_{r-1}/(r-2)=C_r+1/24\). The \((2,2)\) sector at \(r=6\) is code 4 in the [exact six-mask replay](tournament_six_mask_signed_sectors_exact_support_determinants_20261210.md), giving \(\delta_6(2,2)=1/4\). The common-triple boundary gives \(\delta_r(1,r-3)=1/r\) for \(6\le r\le10\), by the earlier certificate and its order-ten continuation below. The recursion gives
\[
 \delta_7(2,3)\ge7/40,\quad
 \delta_8(2,4)\ge103/840,\quad \delta_8(3,3)\ge2/15,
\]
\[
 \delta_9(2,5)\ge4/49,\qquad \delta_9(3,4)\ge64/735.
\]
At ten, evaluating the same formula for \((2,6),(3,5),(4,4)\) gives at least \(1/24\) each. Thus for \(n\ge11\) any common-pair sector loses more than the full cyclic rounding cost, which is at most \(99/24\).

## All other nontransitive objectives and small orders

If the intersection of the bad faces has size at most one, at least nine of the ten deletions are nontransitive. The nine-mask theorem bounds those by \(79n^2/24\); allowing one transitive deletion gives \(791n^2/192\), below the target for \(n\ge29\).

For the remaining odd \(n=11,\ldots,27\), keep floors at each deletion step. Set \(B_6=\lfloor31n^2/24\rfloor\), and let
\[
 B_r=\max\left(\left\lfloor(C_r-1/r)n^2\right\rfloor,
                \left\lfloor B_{r-1}+\frac{2L_{r-1}(n)}{r-2}\right\rfloor\right)
 \quad (r=7,8,9).
\]
These are valid nontransitive integer ceilings by the nine-mask proof, using the exact prefix law for transitive deletions. The ten-mask bound in the current sector is \(\lfloor(9B_9+L_9(n))/8\rfloor\), giving respectively
\[
 495,693,922,1187,1484,1813,2176,2571,2999
\]
at \(11,13,15,17,19,21,23,25,27\), all no larger than the target. For \(n=3,5,7,9\), transpose the centered mask array as in the nine-mask proof. The three-, five-, seven-, and nine-mask ray upper bounds at population ten are respectively \(33,100,198,330\), exactly the formula at those \(n\). These ray upper bounds on the now-transposed objective do not use a regular orientation on the ten-site side. Order one is zero.

## The two order-ten Schur certificates

For the transitive sector, use the ten prefix rays. The row mean of \(W_{ij}=|a_i^{\mathsf T}Sa_j|/2\) on those rays is \(99/6=16.5\). The cycle-Laplacian inverse and notation are as in the nine-mask note. Direct integer checks give maximum outside row sum \(147\) and maximum \(2rW_{ij}+\sum_t\Delta w_i(t)\Delta w_j(t)=294\), with \(r=10\). Thus both corrected outside bounds are \(14.7\), and extra nonprefix mass \(b\) loses at least \(0.45(2nb-b^2)\) from \(C_{10}n^2\). For \(n\ge11\), even one outside vertex loses more than the entire prefix rounding correction. The integer prefix construction attains the result.

For the remaining common-triple sector, reverse \(0,2\) in the transitive objective. The previous star support \(\{3,7,\ldots,511\}\) with masses \(2/10\) at both ends and \(1/10\) internally has stationary value \(161/10\) in the \(W\)-quadratic form. All outside means are at most \(161/10\) and all corrected outside entries at most \(153/10\). The tangent matrix is positive definite. Completing the square as in the nine-mask note gives the desired ceiling \((161/40)n^2=(C_{10}-1/10)n^2\).

Exact check, using integer adjugates for the star matrix:

~~~python
r=10
N=1<<(r-1)
R=[[1]+[1 if j>>i&1 else -1 for i in range(r-1)] for j in range(N)]
def weights(star):
    S=[[(i<j)-(i>j) for j in range(r)] for i in range(r)]
    if star: S[0][2],S[2][0]=-1,1
    SR=[[sum(x*y for x,y in zip(row,v)) for row in S] for v in R]
    return [[abs(sum(x*y for x,y in zip(v,w)))//2 for w in SR] for v in R]

W=weights(False)
A=[(1<<i)-1 for i in range(r)]
out=[i for i in range(N) if i not in A]
D={i:[W[i][A[(t+1)%r]]-W[i][A[t]] for t in range(r)] for i in out}
assert max(sum(W[i][j] for j in A) for i in out)==147
assert max(2*r*W[i][j]+sum(x*y for x,y in zip(D[i],D[j]))
           for i in out for j in out)==294

W=weights(True)
A=[(1<<i)-1 for i in range(2,r)]
out=[i for i in range(N) if i not in A]
o=A[0]
T=A[1:]
B=[[W[i][o]+W[j][o]-W[i][j] for j in T] for i in T]
d,J=1,[]
for k in range(len(T)):
    w=B[k][:k]
    g=[sum(x*y for x,y in zip(row,w)) for row in J]
    e=B[k][k]*d-sum(x*y for x,y in zip(w,g))
    assert e>0
    J=[[(e*x+g[i]*g[j])//d for j,x in enumerate(row)]+[-g[i]]
       for i,row in enumerate(J)]+[[-x for x in g]+[d]]
    d=e

mu=[sum(W[i][a]*(2 if a in (A[0],A[-1]) else 1) for a in A)
    for i in range(N)]
assert max(mu)==161 and all(mu[i]==161 for i in A)
g={i:[W[i][j]-W[i][o] for j in T] for i in out}
u={i:[sum(x*y for x,y in zip(row,v)) for row in J] for i,v in g.items()}
assert d==384000000
assert max(d*W[i][j]+sum(x*y for x,y in zip(g[i],u[j]))
           for i in out for j in out)==153*d//10
~~~

The fixed pair is therefore a complete structural case, not merely “one more bad face.” Its obstruction lives in a binary cut and is preserved under its own one-coordinate deletion recursion.
