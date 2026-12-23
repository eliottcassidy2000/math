# Minimum parity-moment null sets inside a fixed Hamming layer

Circular pass 24, directory 000186. Read source abstract only; no decoding or reduction work. Independent combinatorics, connected to Shannon's truncated moment-frame discussion.

Let C be a nonempty subset of the Boolean cube F_2^N, and suppose all coordinate monomial sums of degree <=r vanish modulo two. Then |C|>=2^(r+1), with equality exactly the affine (r+1)-flats. Here r>=0 and r<N; for r>=N no such set exists.

Elementary proof by induction on N and r: r=0 gives any nonempty even set, minimum two. If a coordinate is constant on C, remove it and use the same degree on the smaller cube. Otherwise split into nonempty slices C0,C1. Multiplication by the coordinate or its complement establishes degree <=r-1 cancellation in both. Their sizes are therefore >=2^r. Equality gives two affine r-flats. Their symmetric difference is also moment-null up to degree r on the smaller cube, by summing the original monomials not using the chosen coordinate. It is either empty, so the two flats coincide, or has size >=2^(r+1), making the two disjoint and their union a minimum affine (r+1)-flat in the smaller cube. Complementary hyperplanes partitioning an affine flat are parallel (nonparallel hyperplanes intersect), so the original two slices are parallel, and their union in the full cube is affine of dimension r+1. Conversely any such flat has all degree <=r pulled-back monomials of degree <=r in r+1 parameters, whose sums vanish.

**Constant layer classification.** Put d=r+1. Parameterize an affine d-flat injectively by coordinates x in F_2^d. Each coordinate of its embedding is c_j+v_j·x, with v_j spanning the dual. The Hamming weight is identically k iff the following hold:
- for each nonzero v, the occurrences with c_j=0 and with c_j=1 have the same multiplicity m_v;
- t=sum_(v!=0)m_v, and among the zero columns exactly k-t are ones and N-k-t are zeros.

Indeed convert bits to signs, and use the independent Walsh characters to force every nonconstant character coefficient to vanish. This is a labelled paired-block Ferrers law. Nonzero labels with m_v>0 span d, so t>=d and such minimizers exist iff d<=min(k,N-k). If d=k=N/2, each of d independent labels occurs exactly twice, with opposite constants; the flats correspond exactly to perfect matchings on N sites, selecting one endpoint of every pair. At smaller d, label relations allow genuine multi-axis sheets, not just matchings.

**Exact count.** Divide by the number 2^d |GL(d,2)| of affine parameterizations of each flat:
```
F(N,k,d) = N!/[2^d |GL(d,2)|] *
  sum_m 1/[(k-t)!(N-k-t)! prod_(v!=0)(m_v!)²],
```
where m ranges over nonnegative integers on the 2^d-1 nonzero labels, t<=min(k,N-k), and the active labels span. Choose the named coordinate slots of each type (v,c); each assignment has the indicated multinomial count. Two parameterizations of the same affine image differ by an affine automorphism. This proves the count without searching over subsets of the cube.

Sample exact counts from summing the formula:
```
(N,k,d)   F
(4,2,2)   3
(6,3,2)   165
(6,3,3)   15
(8,4,2)   7315
(8,4,3)   2520
(8,4,4)   105
```
At the balanced maximal dimension the count reduces to (N-1)!!, recovering the partner register directly.

This is a finite constant-weight moment theorem, not a decoding hardness or cryptographic construction. Archive roots: named dyadic odd-chord torsion flags (which labels survive, rather than merely how many); binary tensor component rigidity (complementary binary pairs as actual components); cubic extinction Pascal rank (moment cancellation by parity). Gauss's recent cyclic majority Ferrers slack law gives a parallel labelled-pair parameterization, but the Walsh characters here impose a distinct exact condition.
