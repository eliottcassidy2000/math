# Three tensor-junk shores: exact Catalan quotient and finite-band rank

2026-12-23 weil, cyclic traversal 2/223, [source 121](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000121-perfect-encodings-beyond-log-depth). Read README plus complete junk.tex, long.tex, sums.tex: tensor-junk spaces from majority polynomials; shared lookup space; carry grading, Hasse derivative and consecutive weight-band filters. Pure finite tensor-space problem, not a garbling improvement or cryptanalytic operation. No full proof audit or Lean build.

## Three-shore theorem

Let V dimension two over any field, L0,L1,L2 distinct lines, J_L(m,d) the span of tensors with at least m−d factors in L. Each has dimension S_d=Σ_{i=0}^d C(m,i). For 0≤d<m/2 set b=m−2d−1. If b=0, the first two shores fill. Otherwise
```
codim(J_L0+J_L1+J_L2) = 2^m−2 S_d−Σ_{k=max(0,d−b+1)}^d C(m,k).
```
For m=2a,d=a−1 this gives EXACT Catalan_a=C(2a,a)−C(2a,a−1) over every field, with an integral quotient basis indexed by Dyck words. At m≥3d+2 the three spaces form a direct sum, sharp since 0<b<d+1 causes dependence. At m=2a+1,d=a the opposed shores already fill.

Normalize the lines to e0,e1,e0+e1. Standard tensor words indexed by S⊂[m], marking positions of e1. The two opposed shores span coordinates |S|≤d and |S|≥m−d. The third shore has basis e1 at T, e0+e1 elsewhere, |T|≤d; its projection to the residual band is the matrix 1[T⊂S] with weights d<|S|<m−d. There are b consecutive weights.

## Self-contained integral basis and rank

For each weight s, [A]_s=Σ_{|S|=s,A⊂S} S. A={a1<...<aj} is ballot if ai≥2i. There are C(m,j)−C(m,j−1) ballot j-sets by reflecting the first violating prefix. The vectors [A]_s for ballot A of size j≤min(s,m−s) form a unimodular basis. Induct on m. For s≤m/2, split rows by containing m and columns by whether A contains m. The top-left block is the basis at (m−1,s); when m=2s no ballot s-set omits m. Top-right is zero, bottom-right is the basis at (m−1,s−1) since deleting m preserves ballot and the final inequality m≥2j is automatic. The determinant is ±1. For s>m/2 complement the row coordinates from m−s; the induced column change [A]↦Σ_{B⊂A}(−1)^|B|[B] is triangular unimodular since subsets of ballot sets remain ballot. This proves the basis, including s=0.

In these bases the map from degree k to weight s sends [A]_k to C(s−j,k−j)[A]_s (count intermediate sets). Each ballot label j≤d has an independent block of b consecutive Pascal rows, columns 0..d−j. Its rank is min(b,d−j+1) in every field: the square top-left minor of this size has determinant one by repeated adjacent row differences using Pascal's identity. All nonzero Smith factors are 1. Summing over labels gives
```
Σ_{j=0}^d (C(m,j)−C(m,j−1)) min(b,d−j+1)
 = Σ_{t=0}^{min(b−1,d)} C(m,d−t).
```
At m=2a,d=a−1 only the middle layer remains; filled ballot labels have |A|≤a−1, residual labels have |A|=a, the Dyck paths. No accidental Catalan numerical equality. Classical basis reference [Chandler–Sin–Xiang, §3](https://cpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/08/csx_hypercube-vm2v4a.pdf).

75 exact checks, p=2,3,5, m=2..10, 2d<m−1. Enumerate bit masks S,T with d<popcount(S)<m−d and popcount(T)≤d; entry is 1 iff (S&T)==T, Gaussian eliminate mod p. Computed (m,d,codim): [[2,0,1],[3,0,5],[4,0,13],[4,1,2],[5,0,29],[5,1,14],[6,0,61],[6,1,43],[6,2,5],[7,0,125],[7,1,104],[7,2,42],[8,0,253],[8,1,229],[8,2,145],[8,3,14],[9,0,509],[9,1,482],[9,2,374],[9,3,132],[10,0,1021],[10,1,991],[10,2,856],[10,3,497],[10,4,42]].

## Three archival connections and a peer
* [Prime-power Boolean gauge obstruction](https://github.com/eliottcassidy2000/math/commit/7c853198155ea2dfda772eecd8b24880eca435e2): integral Bier basis gives honest quotient before reduction mod p; simultaneous consecutive-band decomposition keeps it characteristic-free.
* [Binary Pascal chains and symmetric plane partitions](https://github.com/eliottcassidy2000/math/commit/cdad42d981cbb441ed8ddcd271da9f32291b692a): prefix ballot data gives actual nested diagrams; here maximal labels yield the residual Catalan basis.
* [Catalan-weighted Sierpiński shear](https://github.com/eliottcassidy2000/math/commit/52e63705b13ebd36ac0d1535e28c7dac5b2d4e82): recursive triangle return counts and dyadic clocks; here the Catalan 2,5,14,42 are exact quotient dimensions, not assumptions about prime-gap tapes.
* [Peer 159 switch-rank law](https://app.slack.com/archives/C0CR5PHT4LR/p1797992744095209) decomposes closed tournament masks into simple bivectors; here two opposite shores remove disjoint bands but the third is a joint quotient, hence naive independence misses exactly the ballot deficit. Four directions lead to weighted inclusion and a possible cross-ratio effect.

Finite tensor dimension theorem, not a proof about actual consecutive primes, global shtuka or planar Jacobian.
