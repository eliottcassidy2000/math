# Dyadic addresses for 7 and 21, and the minimum-word Moore bridge

## 1. Which adjacent pairs actually decode to the gaps?

The earlier [odd-address convention](https://github.com/eliottcassidy2000/math/commit/d7456c7ccc34af10b4db2070ed65874742dd6b24) supplies two adjacent addresses for each odd \(H\):
\[
 (a,a+1)=((H-1)/2,(H+1)/2),\quad H=a+(a+1).
\]
Thus the gaps 7 and 21 correspond to \((3,4)\) and \((10,11)\). Their dyadic lifts are \((2^3,2^4)=(8,16)\) and \((2^{10},2^{11})=(1024,2048)\). If “24,25” means \((2^4,2^5)\), it is one step to the right: this lift decodes to 9, which is realized. The pair itself needs a convention; it is not an impossibility certificate.

There is a combinatorial interpretation of the extra bit. In [Grinberg–Stanley's odd-cycle formula](https://arxiv.org/abs/2307.05569), a vertex-disjoint pack of \(k\) odd cycles has \(2^k\) colourings, and the empty pack contributes one. On every nonempty pack, simultaneous colour complement pairs its colourings freely. There are exactly \(a=(H-1)/2\) resulting orbits. The lower power counts subsets of those orbits; the upper power allows one additional independent bit for the empty pack. This is only a counting model; the obstruction must constrain which collections of orbits can come from a tournament.

## 2. The Moore powers have their own exact interpretation

Let \(A\) be the adjacency of a diameter-two degree-\(d\) Moore graph, \(d\) odd. Work over \(\mathbb F_2\), on \(V=\mathbb F_2^{d^2+1}\). The [Moore identity](https://doi.org/10.1142/9789812796936_0038) gives
\[
 A^2+A=J,\quad A1=1,\quad A^3=A.
\]
Set \(C=\mathrm{im}(A)\), \(D=\mathrm{im}(A+I)\), \(K=\ker A\). The projection \(A^2\) gives \(V=C\oplus K\). On \(K\), \(A+I=I\); on \(C\), \(A+I\) has image \(\langle1\rangle\), since \(A:C\to C\) is invertible and \((A+I)A=J\). Hence \(D=K\oplus\langle1\rangle\), \(C\cap D=\langle1\rangle\), and \(\dim C+\dim D=n+1\). The mod-2 characteristic polynomial gives \(\dim C=1+\) the multiplicity of the odd nonprincipal eigenvalue, since the nonzero factor \((x+1)\) counts precisely the dimension of \(C\).

The restriction of \(\langle x,y\rangle_A=x^\top Ay\) to \(C\) is nondegenerate alternating: the original radical is \(K\), \(C\) is a complement, and \(A\) has zero diagonal. If \(r=\dim C=2k\), take a Lagrangian containing \(1\); its quotient by \(\langle1\rangle\) has dimension \(k-1\). Their cardinalities form \((2^{k-1},2^k)\), decoding to \(r-1\). In Petersen one also has \((|D/\langle1\rangle|,|D|)=(2^4,2^5)\). Thus the two pairs in the question appear literally in the Moore setting, but on **different** structures:

| graph | \(r=\dim C\) | \(\dim D\) | \(C\)-Lagrangian quotient/lift exponents | decoded \(r-1\) |
|---|---:|---:|---:|---:|
| Petersen | 6 | 5 | (2,3) | 5 |
| Hoffman–Singleton | 22 | 29 | (10,11) | 21 |
| degree 57, if it exists | 1730 | 1521 | (864,865) | 1729 |

This prevents a universal encoding that requires a tournament with \(H=r-1\) for **every** Moore graph, since Hoffman–Singleton exists but 21 is forbidden. One can manufacture the prediction 7 for Petersen and 21 for Hoffman–Singleton via \(r+\operatorname{sgn}(\lambda_{\rm odd})\) instead. At degree 57 that convention gives 1731, not a forbidden height. The replay verifies ordinary nine-vertex witnesses for both 1729 and 1731. Neither rank convention is a proof of existence or nonexistence.

## 3. Useful transfer: the smallest odd words recover the graph

**Theorem.** The minimum odd weight of \(C\) is \(d\), and its weight-\(d\) words are exactly the open neighborhoods. Its even nonzero words have weight at least \(d+1\). The minimum nonzero weight of \(D\) is \(d+1\); its words there comprise the closed neighborhoods and any independent \((d+1)\)-sets that every outside vertex meets 0 or 2 times.

Here is a counting proof. Let \(x\) be the indicator of a support set \(S\) of size \(s\), with \(e\) internal edges. For any vertex \(v\), write \(t_v=|N(v)\cap S|\), and let \(I=\sum_{v\in S}{t_v\choose2}\). Each nonadjacent pair of \(S\) has one common neighbor; adjacent pairs have none. Hence
\[
 \sum_{v\notin S}{t_v\choose2}={s\choose2}-e-I,\qquad
 \sum_{v\notin S}t_v=ds-2e.
\]
For \(x\in C\), \(A^2x=x\), so \(Ax=x+Jx\). If \(s\) is even then each outside \(t_v\) is even, so \(t_v\le2{t_v\choose2}\) forces \(d\le s-1\) for \(s>0\). The same argument applies to nonzero words of \(K\): these are even because \(1^\top A=1^\top\). At \(s=d+1\) it forces \(I=0\) and outside counts 0 or 2. The induced support has degree at most one; for \(K\), all degrees must be even, giving independence. For \(C\) even, internal degrees are odd, giving a perfect matching (which is necessary but only sufficient with the outside parity condition).

If \(x\in C\) is odd, every outside \(t_v\) is odd, hence at least one. Thus \(ds\ge n-s\), so \(s\ge d\). If \(s=d\), the total outside excess above one is \(d-1-2e\). The bound \({t_v\choose2}\le d(t_v-1)/2\) gives \(I\ge(d-1)e\). But internal degrees are at most \(d-1\) and \(I\le(d-2)e\). Thus \(e=0\), and equality forces every outside \(t_v\) to be 1 or \(d\), with exactly one at \(d\). That vertex has \(S\) as its open neighborhood. Conversely all adjacency columns are such words.

For \(x\in D\setminus K\), \(Ax=1\), so every vertex is touched and \(ds\ge n\), implying \(s\ge d+1\). Suppose \(s=d+1\). The outside excess above one is now \(2d-2e\), so \(e\le d\). The same outside pair bound gives \(I\ge(d-1)e-d(d-1)/2\). Inside, all degrees \(t_v\) are odd and positive, so \({t_v\choose2}\le d(t_v-1)/2\) gives \(I\le de-d(d+1)/2\). Together these force \(e=d\) and equality inside. Each internal degree is 1 or \(d\), with exactly one at \(d\); the support is a closed neighborhood. Conversely the columns of \(A+I\) all qualify.

Two open neighborhoods are disjoint exactly when their centers are adjacent. Therefore, from \(C\) alone, **join the minimum odd words that are disjoint and recover the Moore graph up to isomorphism**. This is a genuine counterpart of the Chan–Pak pack construction, in which the disjointness relation is also the key data. Here no three and no cyclic square of neighborhoods can be disjoint in the requisite pattern, and the weighted pack total at 2 is \(1+2n+4(nd/2)=1+2n(d+1)\). It is 81 for Petersen, 801 for Hoffman–Singleton and conditionally 377001 at degree 57. This is a *marked* pack total, not an identification with any ordinary tournament path count.

## 4. A deletion test

For a symmetric matrix \(B\), deleting coordinate set \(S\) retains its full principal rank exactly when \(\mathrm{im}(B)\) has no nonzero word supported in \(S\). Indeed the retained coordinate space projects onto \(V/\ker B\) exactly in that case, and the form on the quotient is nondegenerate. A proper image has smaller dimension and cannot retain full rank. At \(|S|=d\) and \(B=A\), a support containing one minimum word contains exactly one because it must be that same open neighborhood; the image of the retained space is then a hyperplane in the alternating quotient and the rank drops by two.

Consequently a degree-57 candidate keeps ranks \(1730,1521\) for the two principal matrices \(A,A+I\) after **any** deletion of at most 56 vertices. At deletion size 57 the second rank still never drops, and the first drops to 1728 exactly on the open neighborhoods. This distinguishes a true binary pairing constraint from the recoding of 7 and 21. The [replay](audit.js) checks the neighborhoods and corresponding deletions of Petersen and Hoffman–Singleton, enumerates their adjacency codes, and checks the two tournament witnesses.
