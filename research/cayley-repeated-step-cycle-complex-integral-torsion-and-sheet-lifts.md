# Integral torsion and signed physical lifts for repeated-step Cayley p-cycle complexes

26 December 2026. Extends the connected ternary example and the [all-odd-prime p-cycle saturation construction](https://github.com/eliottcassidy2000/each-problem/commit/2b81bface4c02cd297c4014c977021bd38d63420). The arithmetic denominator has an exact homology interpretation, and it provides a complete **signed** integral lift criterion even on actual endpoint sheets. In particular the type-relaxation optimal leftover patterns are realizable as literal directed cycles/trails on a sheet and their complements admit signed integral combinations of the lifted p-cycles. Nonnegative physical decomposition remains a different, open condition at unsaturated t.

Set q=p-1 for odd prime p, steps a_j=(-q)^j mod n, j mod k, with distinct steps, a_0=1 and each a_j a unit. Put s_j=(-q)^j over the integers, N=|(-q)^k-1|, d=N/n. Assume n|N and n>q. On the oriented Cayley graph, attach one oriented p-gon for the named directed cycle starting at x with q successive steps a_j followed by a_{j+1}=-q a_j, for all x,j. Call this the repeated-step cycle complex X. In the large-modulus prime family these are exactly the directed p-cycles; if a small exceptional parameter has additional short cycles, X denotes only these named repeated-step faces, NOT the full flag/tournaplex complex.

**Theorem.**
    H_1(X;Z) = Z/d,  H_2(X;Z) = Z^(n-1),   pi_1(X) = Z/d.
For the uniform t-sheet independent-fiber blowup X[t], attaching every literal lift of every named face,
    H_1(X[t];Z) = Z/d,  pi_1(X[t]) = Z/d,
    H_2(X[t];Z) = Z^(nt-nkt^2+nkt^p-1).
Projection to X is an isomorphism on H_1 and pi_1. In particular this is integral torsion, independent of how the endpoint sheets are named, not a scalar count discrepancy.

For an integer signed arc bank c on X[t], an integer signed sum of actual directed p-cycle boundaries equals c **iff** (i) its vertex boundary is zero and (ii) its coarse winding sum is zero modulo d. Equivalently, if C_j is the total signed coefficient on step-j arcs, the conditions are vertex balance plus integrality of the unique type-count solution q x_j+x_(j-1)=C_j. This gives a necessary and sufficient signed lift test for *literal* endpoint sheets, not merely coarse parallel capacities.

## 1. Eliminate cells on the named unit circle

Use e_j(x) for the oriented step-j edge from x to x+a_j. Its named 2-cell boundary is
    b_j(x)=sum_(i=0)^(q-1) e_j(x+i a_j) + e_(j+1)(x+q a_j).
For j=0,...,k-2 use these n relations as unit pivots to eliminate each step-(j+1) edge, exactly once. More explicitly, write P(x,s) for the signed unit-step chain from the integer lift of x to x+s, projected to the circle mod n, using backwards unit edges with negative coefficient for s<0. Because P(x,s)+P(x+s,t)=P(x,s+t), the relations express
    e_j(x)=P(x,s_j)  in the quotient after j eliminations.
This is immediate by induction: traversing q consecutive step-j chains backwards from their finish is P(x+q a_j,-q s_j)=P(x+q a_j,s_(j+1)). It also works on the actual graph path level because the q path words concatenate and cancel inverse edges.

After eliminating k-1 groups, the remaining 1-skeleton is the unit directed n-cycle, and the n final faces have the same signed chain boundary
    P(x,q s_(k-1)+1)=P(x,1-(-q)^k)=±d C
where C=sum_x e_0(x) is the unit circle. There is no rank assumption. The remaining n relations are identical multiples of this single primitive cycle chain. Hence integral homology is Z/d in degree one and free rank n-1 in degree two. For the fundamental group, choose a spanning tree of the unit circle. The elimination substitutes each eliminated edge using its face relator, leaving exactly one loop generator, with each remaining relator its ±dth power. Thus the fundamental group is cyclic of order d as well.

In particular for the infinite odd-k prime construction n=(q^k+1)/p^a, a=v_p(q^k+1), the first homology is Z/p^a, with p-power *arbitrarily deep* by choosing k divisible by high powers of p. The class of the full original arc circulation is
    sum_j s_j = (q^k+1)/p = n p^(a-1)
times the generator C, which has order exactly p because n is prime to p. This explains why the saturation threshold for all arcs is p, even when the ambient first homology has much larger exponent. Individual arbitrary balanced arc banks can test the higher p-adic digits.

## 2. Endpoint sheet blowup does not add another signed obstruction

We use a general elementary fact about planar-cell boundary words; no geometric embedding of this complex in a surface is assumed. Consider the edge-and-face complex where each polygon visits distinct coarse vertices, and blow up vertices into independent t-sheets with every literal edge and polygon lift. Suppose at every coarse vertex v its **corner graph** is connected: vertices of the corner graph are incident coarse edges, with two joined when they are consecutive at v in a face.

For a clone v_a choose the reference clone v_0. A connector from v_0 to v_a is the length-two path going through any chosen neighbor sheet w_b, along the same incident coarse edge twice (with the appropriate directions reversed when traversing an edge backwards). Two consecutive incident edges at v belong to some literal coarse face. The two face lifts differing only in the v sheet show that the connector through the first edge is homotopic, relative endpoints, to the connector through the second: the common path around the other vertices cancels. This works for **any** chosen sheets of the two other corner vertices, since every literal lifted face is present. Thus connectivity of the corner graph makes the connector independent, up to homotopy, of both the coarse neighbor and its clone. Every other lifted edge is homotopic relative endpoints to the reverse connector at its tail, the reference-sheet edge, then the connector at its head, by choosing the connector through that very edge and cancelling the backtracking subpath. In a loop all connectors telescope, reducing it to the base reference-sheet loop. Projection composed with the reference inclusion is the identity. This proves an isomorphism on pi_1 (and equivalently the integral chain version proves H_1 directly by subtracting two lifted face boundaries).

Our Cayley p-gon corner graph at each vertex has two ports per step type, an incoming and an outgoing port. The straight part of the repeated-step polygon joins incoming j to outgoing j (q>=2); its two turns join incoming j to outgoing j+1 and incoming j+1 to outgoing j. Thus the corner graph is connected. The projection isomorphism applies for every t, without a condition on t or p.

The cell counts in X[t] are V=nt, E=nkt^2, F=nkt^p; its H_1 is finite and H_0=Z, so H_2 is free of rank F-E+V-1. Equivalently the exact integral Smith diagonal of the boundary map C_2->C_1 has E-V unit entries, one d, and otherwise zero (with the appropriate rectangular dimensions). Indeed its cokernel is an extension of H_1 by the free image of the vertex boundary, which splits. It is not merely a modulo-p rank calculation.

The full arc circulation of X[t] projects to t^2 times the base circulation. For the prime-power d family its class is zero precisely when p divides t. This is an independent signed arithmetic explanation of the saturation threshold in the earlier theorem. Sufficiency for nonnegative partition at p|t still uses the incidence-coloring construction; the homology calculation alone cannot supply positivity.

## 3. Complete signed lattice criterion

If c has zero vertex boundary, let C_j be its sum on all oriented step-j arcs. Its projected winding is the integer
    W(c)=(sum_j s_j C_j)/n,
because projecting a balanced chain to the cyclic group gives zero sum mod n. The elimination in section 1 maps its H_1 class to W(c) mod d. Thus c is a sum of signed face boundaries if and only if it is balanced and sum_j s_j C_j ==0 mod N.

Now define the cyclic type matrix M by (Mx)_j=q x_j+x_(j-1). Its determinant has absolute value N=q^k-(-1)^k. The functional C->sum s_j C_j mod N vanishes on its image since q s_j+s_(j+1)=0 modulo N. It is onto (s_0=1), and the image has index N by the determinant, so its kernel is exactly M Z^k. This verifies equivalence to existence of integral type totals. Unlike the relaxed type-count argument by itself, the vertex-balance check is required; the complete signed physical criterion then follows from H_1. In particular it needs no extra hidden endpoint-sheet congruence beyond those two tests. This does NOT solve Boolean corner-label consistency for a nonnegative packing, where many signed solutions may have negative coefficients.

## 4. Relaxed type-optimum deficits realized by literal Eulerian leftovers

For the odd k prime construction let nt^2=pQ+r, 1<=r<=q; r is nonzero when p does not divide t. The [sharp type-deficit lower bounds](https://github.com/eliottcassidy2000/each-problem/commit/2b81bface4c02cd297c4014c977021bd38d63420) have a concrete geometry. We construct an actual balanced leftover bank D on the lifted graph with the exact optimal relaxed type-count pattern. Removing D leaves a bank satisfying the signed criterion above. No claim of a nonnegative partition follows.

* If r<q, the optimal relaxed block counts are x_j=Q and d_j=r at every step j. The directed walk using steps a_0,a_1,...,a_(k-1) once each closes since sum s_j=N/p is divisible by n. In fact it is a simple k-cycle: partial sums (1-(-q)^j)/p are distinct mod n, since p is invertible and the order of -q is k. Take r distinct translations of this cycle, all on the same reference sheet. They cannot share an oriented edge because each uses each step once, with distinct translated start. This realizes all d_j=r (leftover size kr) and winding r d/p, exactly the full arc class.
* If r=q, use z_j=1 at odd j and 0 at even j, giving x_j=Q+z_j. The optimal residual d_j is q at j=0, zero at odd j, and q-1 at even j>=2. Build a closed directed trail using q copies of step a_0, followed by q-1 consecutive copies of each of a_2,a_4,...,a_(k-1) in increasing index order. Its signed integer step sum is
      q+(q-1)sum_(j=1)^((k-1)/2) q^(2j) = q(q^k+1)/(q+1) = q N/p.
  This closes mod n. In each constant-step run the starting vertices are distinct since a_j is a unit and q<n; distinct runs use distinct steps, so no directed edge repeats even if vertices repeat. The trail lifts entirely on one reference sheet, realizes the exact relaxed residual, and has winding qd/p. At p=3 this specializes to the explicit length (k+3)/2 leftover trail, with two step-one arcs and one of each positive even-power step.

Therefore in both cases the exact optimal defect *support* is physically realizable on the sheeted graph, and a signed integral cover of its complement exists on those very sheets. This extends the coarse parallel-capacity antiderivative argument. Positive coefficients remain the missing condition. For a fixed t and a chosen such signed solution with finitely many negative coefficients, adding p t^(p-2) to the parallel capacity of every physical arc and one to each face coefficient preserves the same leftover and eventually makes the combination nonnegative (every physical arc lies in p t^(p-2) literal lifts). This is a parallel-capacity result, not a simple-sheet decomposition at the original t.

## 5. Exact checks

For ternary n=11,k=5, d=3, there are 55 original arcs and 55 named triangles. Direct modular Gaussian elimination of the literal lifted boundary columns yields:

|t|V|E|F|rank mod 2 and 5|rank mod 3|integral H2 rank|
|---:|---:|---:|---:|---:|---:|---:|
|1|11|55|55|45|44|10|
|2|22|220|440|199|198|241|
|3|33|495|1485|463|462|1022|

The modulo-three H1 dimension remains one on all sheets, while it is zero modulo two and five. This is independent verification of the rank consequences; the integral cyclic order and pi_1 are proved by elimination above, not inferred from modular rank alone. The same signed elimination along the unit circle gives d=27 for the *named* n19,k9 repeated-step subcomplex (this modulus has additional cycles, excluded here), d=117 for the n35,k12 small seed, and d=775 for p5,n1353,k10. In the last two cases even k is allowed by the stated distinct-step hypotheses, and the winding sign is reversed; the prime-family all-arc class/trail formula was stated for odd k.

Direct rank replay for the small lifted case:
```python
from itertools import product
n,k=11,5
A=[pow(-2,j,n) for j in range(k)]
for t in range(1,4):
 V=n*t;E=n*k*t*t;F=n*k*t**3
 def eid(x,j,a,b):return ((x*k+j)*t+a)*t+b
 faces=[(eid(x,j,a,b),eid((x+A[j])%n,j,b,c),
         eid((x+2*A[j])%n,(j+1)%k,c,a))
        for x in range(n) for j in range(k) for a,b,c in product(range(t),repeat=3)]
 assert len(faces)==F
 for p in [2,3,5]:
  piv={}
  for face in faces:
   col=[0]*E
   for i in face:col[i]=(col[i]+1)%p
   for i in range(E):
    if col[i]==0:continue
    if i in piv:
     z=col[i]
     for j in range(i,E):col[j]=(col[j]-z*piv[i][j])%p
    else:
     z=pow(col[i],-1,p)
     for j in range(i,E):col[j]=col[j]*z%p
     piv[i]=col;break
  assert E-V+1-len(piv)==(1 if p==3 else 0)
  print(t,p,len(piv))
```

## Archive connections and scope

The [finite Frobenius phase overlap forests](https://github.com/eliottcassidy2000/absolute-shtuka/blob/023729ab3a10877c587ad7d2b3fcb7c5f6f23e6b/research/M82773-sparse-frobenius-phase-holonomy-forests.md) likewise distinguish finite winding data from actual realized chart gluing. The [paired monodromy packing](https://github.com/eliottcassidy2000/math/commit/34e64e25967a2d1898993c3570f3a566dd3cf881) preserves named overlap rather than equating scalar counts. The [corner-graph affine two-sheet test](https://github.com/eliottcassidy2000/each-problem/commit/d2b70f8b149e7227501979bb9157410658bd0760) keeps exactly the additional Boolean matchings that signed homology forgets: our projection theorem proves there is no further *linear signed integral* obstruction, not that all nonnegative corner tests pass. Also this uses the initially directed-cycle complex, not the complete triangle-reversal graph after orientations are changed, so no general reachability claim for dynamic p-cycle reversal follows. No absolute-shtuka or global tournament-spectrum theorem follows.
