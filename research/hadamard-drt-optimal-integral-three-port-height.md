# Optimal-height common integral DRT/conference projection

Strengthens [Shannon's global three-port chart](https://github.com/eliottcassidy2000/math/commit/351e463cb4dca7d1b7f9b06036a67528f738e7a9). All integral commuting projections onto the named three-site module have an exact quadratic height law.

Let A be the adjacency matrix of a doubly regular tournament or conference graph of odd order q=2d+1, L=dI-A, and fix root e. The named image E consists of vectors constant on the two d-element shores N (out-neighbors of e) and M (remaining vertices), arbitrary at e. This is precisely span_Z(e,1-qe,Le). A projection P onto E has three row types r at e, v on N, u on M.

**Classification.** Every integral projection commuting with L,J has, uniquely, the form
```
r = 1^T - d s
v = 1^T - s A
u = -1^T + s + s A
```
where s is an integer row with s_e=0 and each shore sum 1.

Proof: Since P fixes E, r_e=1 and r sums to zero on each shore. Commutation with J gives r+d(u+v)=1^T. Row e of PL=LP gives rL=d(r-v), so v=r-rL/d. Therefore u=(1^T-(d+1)r+rL)/d, and integrality implies rL=0 mod d and r=1^T mod d. This produces exactly s above. Conversely these formulas give integer rows with P fixing E: restriction to E has r reading the root, and v,u follow from the row-e Laplacian and sum. The image is E. The sum condition gives commutation with J. For commutation with L, the difference PL-LP takes values in E, and has root and total sum zero by construction. Its root after applying L is also zero: root row of LPL is rL², and root row of L²P equals rL² by the shared quadratic identity L²=qL-qcI+cJ (where c=(q±1)/4). Root, sum and root-after-L determine any vector on E, so the difference vanishes.

**Exact height.** Every such P has
```
||P||_F² = (2d²+d)||s||² + 1-4d .
```
Indeed for either type, AA^T+(I+A)(I+A)^T=(d+1)I+dJ. For DRT, AA^T=(d+1)/2 I+(d-1)/2 J and A+A^T=J-I; for conference AA^T=(d/2)I-A+(d/2)J. Expand the squared norms of r,v,u and use sum(s)=2; the total is ||r||²+d(||u||²+||v||²). The smallest ||s||² is 2, attained ONLY by s=e_x^T+e_y^T with x,y on opposite shores. Thus precisely d² projections minimize Frobenius height, minimum 4d²-2d+1. These same projections attain optimal entry height max(1,d-1): any integral r must contain a negative entry <=1-d on each shore if d>1, while v and u for a two-site s have only entries -1,0,1. At q=27, height is 12, Frobenius squared 651, and 169 optimal named choices. No prime-specific selection is involved.

The proof has no field assumption and includes composite DRTs. Exact direct multiplication verified every opposite-shore choice for Paley tournaments/graphs of prime orders 3,5,7,11,13,19,23,29,31,37,43,47, checking P²=P, PL=LP and Frobenius formula. These are 1+4+9+25+36+81+121+196+225+324+441+529=1992 projection checks. (The theoretical result is independent of these examples.) For heterogeneous inflation, block-diagonal optimal projections commute with every all-ones off-diagonal block, giving the same common integral height bound per block; the exact global Frobenius minimum within blockwise projections is the sum of the local minima.

Archive routes:
- [Mixed row-column conditional information](https://github.com/eliottcassidy2000/abstract-structures/commit/d06f1b807dee7b1d3e081d47690a6888fd91d365): rank-zero discrepancies can hide actual transport; here all r,v,u are reconstructed.
- [Common phase parking](https://github.com/eliottcassidy2000/abstract-structures/commit/2a2bb096de741a012efaaa25d3106eae7656eea1): the same physical two-shore address works for every comparison.
- [Primitive half-edge lattice](https://github.com/eliottcassidy2000/math/commit/0134a5f70c9c8b55e5262c023cfa6818b114bd16): integral saturation and actual marked height differ; here both are exact.

This is a finite common-lift height theorem, not an existence proof of absolute shtuka.
