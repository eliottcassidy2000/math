# The terminal cut is unimodular after centering

[Hadamard's four terminal invariants](https://github.com/eliottcassidy2000/math/blob/d8dce1e6ec9265d0e88d073e49526515b6b8dd52/research/hadamard-chan-pak-terminal-bank-four-invariants.md) and the [terminal-triangle compiler](https://github.com/eliottcassidy2000/math/blob/5bfddaaa2ac3ea40818aeec90e6384e5671dfdfd/research/gauss-chan-pak-strong-tail-triangle-endpoint-gap.md) give an exact integral cut test. For all strong terminal completions the infinite prefix-by-terminal table has rational rank four, both before and after centering. The raw Hamilton-count table has nonzero Smith factors **(1,2,2,4)**. Center at Q=(H−1)/2 and **all four factors become 1**. This is a prefix-to-terminal matrix, not Shannon's internal reversal transfer or Lagrange's two-apex full continuation matrix.

Let u be the apex and M the terminal tournament, all chain vertices beating all of M. The four terminal statistics are:
* a=H(M);
* b=the number of ordered splits of M into two directed paths, the first nonempty and ending at a vertex that beats u, with no constraint on the second;
* c=the number of Hamilton paths of M starting at a vertex beaten by u, minus a;
* d=the count defining b, but require the second path to be empty or start at a vertex beaten by u.

If the word has value B and last bit ε then the count is
```
a H(word) + b B + d_0 [ε=0] + d_1 [ε=1],  d_0=c+d, d_1=d.
```
Indeed when the post-apex run has chain vertices, summing the possible first chosen bit gives B, whereas imposing the bare one-apex boundary at both ends gives H(word)−[ε=0]. The remaining cases give c and d as stated. Every marked terminal vertex must reach some vertex beating u for strong connectivity; with a leading one in the chain this is sufficient.

For the centered counts use the prefix row
```
((H(word)−1)/2, floor(B/2), [ε=0], [ε=1])
```
and terminal column
```
(a, b, (a+d_0−1)/2, (a+b+d_1−1)/2).
```
Both are integral by Hamilton-path parity. The first four prefix words 10,100,1,11 give a unimodular matrix of these rows. Four terminal columns give determinant +1 up to transpose:
```
 3  9  1  7
 3  6  2  6
 5 22  5 18
 5 18  4 15
```
For the first two take the triangle (increasing chain with reversed edge 2→0), and let u beat respectively no vertices and just vertex 2. For the next two take the four-vertex chain with reversed edge 3→0, and let u beat only vertex 0 or only vertex 2 respectively. Every one gives a strong tourney on each of the chosen prefixes. Thus the centered evaluation block is unimodular and the factorization proves rank four for the whole matrix. In particular there is no additional integral obstruction after centering in this **terminal** chart.

For the raw chart the prefix vectors use (H,B,θ_0,θ_1) and their image lattice is defined by H≡θ_0+θ_1, B≡θ_1 mod 2. The raw terminal vectors (a,b,d_0,d_1) satisfy d_0≡0, b+d_1≡0 mod 2. The four displayed witnesses generate these respective lattices of index four (their coordinate changes from centered bases each have determinant four). The raw 4×4 evaluation block, after unimodular row and column changes, is
```
 5  5 11  9
13  9 37 23
23 17 65 41
25 15 81 45
```
whose successive determinantal divisors are 1,2,4,16. Every other evaluation row and column is an integral combination of the corresponding four generator rows or columns. This proves the exact raw Smith factors (1,2,2,4), rather than inferring them from the determinant alone.
