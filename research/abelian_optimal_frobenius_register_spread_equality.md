# Equality in the elementary-abelian prime-register budget

[Euler's label optimum](https://github.com/eliottcassidy2000/translations/commit/492fd201f7e38bf63152f71059a06da5ab92870b) is \(p^r+p^{\lceil r/2\rceil}\) for a positive proper-coset register covering all dual characters of an elementary abelian group of rank r. Equality has a rigid projection structure. In even rank it is precisely a spread, not just an example made from field multiplication. Odd rank has two genuinely different equality types and a useful constraint on any mixed optimizer.

Write the dual vector space as V, put \(d=\lceil r/2\rceil\), and let U be a largest observed subspace. The same two lower bounds in Euler's note force \(|U|=p^d\) at equality. Every other observed W must satisfy \(U+W=V\), since otherwise its intersection with U exceeds the dimension minimum and its actual coverage outside U falls strictly below the projection bound. Moreover the outside parts \(W\setminus U\) must partition \(V\setminus U\): any overlap would make the sum of their capacities strictly greater than the size actually covered. Conversely these conditions on a family with a largest subspace of dimension d force cost \(p^r+p^d\), since each W contributes exactly \((1-p^{d-r})|W|\) distinct points on the outside.

## Even rank: spreads are all the optimizers

If \(r=2d\), each other W has dimension exactly d and meets U only in zero. The partition condition implies any two observed subspaces meet only in zero, so their nonzero vectors partition V without exception. This is precisely a d-spread. Conversely every d-spread is an optimizer, whether or not it arises from extension-field multiplication. Thus the equality classification is an exact translation between optimal Galois-label budgets and finite projective spread geometry; the arithmetic bound is still separate.

## Odd rank: two extreme types and the common-line condition

Let \(r=2e+1\), so U has dimension \(e+1\). Every other W has dimension e or \(e+1\); it meets U in zero or a line, respectively. Any two other \((e+1)\)-dimensional subspaces intersect nontrivially by the dimension inequality; the outside partition forces that intersection into U, so they share the same line \(L\subset U\). If there is exactly one such W it already specifies L. All large subspaces in an optimizer with any such W consequently share one common line (including U).

If there are no other large subspaces, there are \(p^{e+1}\) complements of dimension e. For example fix \(U=\mathbb F_{p^{e+1}}\) as an \(\mathbb F_p\)-space, identify \(V/U\) with an e-dimensional additive subspace of it, and use the graphs of multiplication by all \(a\in\mathbb F_{p^{e+1}}\). At each nonzero quotient vector each target in U is hit exactly once.

There is a different extreme: lift an e-spread of V/L from dimension \(2e\). All \(p^e+1\) subspaces then have dimension \(e+1\) and pairwise intersection exactly L. These are all the optimizers with uniform \((e+1)\)-dimensional rows: quotienting the common line recovers the spread. Both extreme families have total budget \(p^{2e+1}+p^{e+1}\), despite having different numbers of experiments and different shared null directions.

More generally if b other large subspaces occur, the number of small complements must be \(p^{e+1}-p b\). In a fiber above a nonzero vector of V/U, a large W occupies a full affine copy of L and a small complement occupies one point. Thus all the large rows occupy distinct residues in U/L in every fixed nonzero fiber; for each remaining residue exactly p small rows must occupy its p individual sites. This is a concrete additional feasibility test for a mixed optimizer, not a claim that every count satisfying the divisibility condition is realizable.

## Mixed rows are quantized in units of \(p^e\)

The [concurrent equality classification](https://github.com/eliottcassidy2000/translations/commit/1b75b045603e0692bdf022019bdb5171f28bf78b) describes the same common-line geometry. Fourier transform across that line gives a strictly stronger constraint than counting one projected fiber. Write h for the number of large rows (including U) and s for the number of small rows in an odd-rank optimizer with a common line L. The indicator identity is
\[
\sum_{W\ {\rm large}}1_W+\sum_{W\ {\rm small}}1_W
   =1_V+(h-1)1_L+s\,1_{\{0\}} .
\]
Each nonzero point outside L belongs to exactly one row; each nonzero point on L belongs to exactly the h large rows. Now take an additive character \(\xi\) nontrivial on L. The Fourier transform of the whole space, the line and every large row vanish. Each small row contributes either \(p^e\) or zero depending on whether \(\xi\) annihilates it. Thus **\(p^e\mid s\)**, and *exactly* \(s/p^e\) small rows are annihilated by every such \(\xi\). This means any partially mixed optimizer must use
\[
s=j p^e,\qquad h=1+(p-j)p^{e-1}
\]
for an integer \(1\le j\le p-1\); the endpoints are the two extremes. No single large-for-small swap is possible once \(e>1\). For rank three these values are all attainable: take a line spread of V/L (all lines in the two-dimensional quotient), lift it, and replace any chosen lifted plane other than U by its p distinct lines complementary to L. Each chosen plane is partitioned by those small lines outside L; no other plane's coverage is changed. For higher odd rank the divisibility is necessary; no sufficiency is asserted.

## Binary mixed optima meet dual hyperovals; rank five forbids them

For \(p=2\), the quantization leaves only one possible mixed count in rank \(2e+1\): \(s=2^e\) small rows and \(h=2^{e-1}+1\) large rows. Modulo the shared line L, each uncovered nonzero vector belongs to exactly two projected small rows. Two small rows meet trivially before quotienting, so their projected intersection has dimension at most one. Counting pairs via the double-covered vectors shows that *every* pair of projected small rows meets in a line: the uncovered vector count is
\[
2^{2e}-1-(2^{e-1}+1)(2^e-1)=\binom{2^e}{2}.
\]
No three meet in a nonzero vector. Thus the projected small rows form what finite geometry calls a dimensional dual hyperoval: \(2^e\) e-spaces with pairwise one-dimensional intersections and zero triple intersections. The complement must be partitioned by the \(2^{e-1}+1\) large quotient rows. To lift back, choose a splitting of V over L. A projected row P_i then lifts to the graph of a linear form \(\ell_i:P_i\to\mathbb F_2\). If \(x_{ij}\) is the unique nonzero vector of \(P_i\cap P_j\), the lift condition is precisely \(\ell_i(x_{ij})+\ell_j(x_{ij})=1\). This is an exact finite marked-edge feasibility test in addition to the complement packing.

Already in rank five over \(\mathbb F_2\), the mixed count is impossible. The quotient has dimension four, and there would be three pairwise disjoint large quotient planes. Send the first two to the coordinate planes \(A,B\cong\mathbb F_2^2\); the third is the graph of an invertible \(A\to B\) map, which can be normalized to identity. Every plane avoiding these three must be the graph of an invertible T for which T−I is invertible. In \(\mathrm{GL}_2(2)\) there are exactly two: its two three-cycles on the three nonzero vectors. Thus there are only two possible projected small planes, and the two-fold incidence requirement would need each twice. Two lifts of the same plane in its three-dimensional preimage necessarily intersect, contradicting disjointness of the small rows. Consequently the largest-row family is entirely one extreme or entirely the other in this first higher-rank binary case, even though Fourier divisibility alone permits a mixture.

## Rank seven over F2 also has no mixed optimum

Here e=3. A mixed cover has five large six-dimensional-quotient rows and would need eight projected small rows. Normalize two of the five large quotient three-spaces to the two coordinate subspaces, and the third to the graph of I. The fourth is the graph of a matrix T such that T and T−I are invertible. Its characteristic polynomial is irreducible of degree three (a reducible cubic would have a root 0 or 1), so it is conjugate to a companion of \(x^3+x+1\) or \(x^3+x^2+1\). Exchanging the coordinate halves inverts all graph maps; the two polynomials are reciprocal. We may therefore use the companion with columns encoded as (2,4,3), where bits represent vectors of F₂³. The fifth large quotient space is a graph U with U, U−I, U−T invertible.

Every projected small space must be disjoint from the large spaces. It must thus be the graph of a fourth comparison matrix R with R, R−I, R−T, R−U invertible. There are twelve possible U, and the corresponding numbers of candidate R are 0 for seven choices and 4 for five choices. In particular no choice can supply the eight distinct projections required by a mixed optimum. Here is a complete small replay of the only enumeration; the encoding stores the three binary columns in three successive groups of bits.

```js

const I = 1 | (2 << 3) | (4 << 6), T = 2 | (4 << 3) | (3 << 6);
const act = (a,x) => ((x&1) ? a&7 : 0) ^
                     ((x&2) ? (a>>3)&7 : 0) ^
                     ((x&4) ? (a>>6)&7 : 0);
const invertible = a => [...Array(7)].every((_,i) => act(a,i+1) !== 0);
const bank = Array.from({length:512}, (_,a) => a)
    .filter(a => [a,a^I,a^T].every(invertible));
const histogram = {};
for (const u of bank) {
  const n = bank.filter(a => invertible(a^u)).length;
  histogram[n] = (histogram[n] || 0) + 1;
}
if (bank.length !== 12 || histogram[0] !== 7 || histogram[4] !== 5)
  throw Error("normal-form table mismatch");

```

This closes ranks five and seven in the binary mixed model. It does not rule out mixed rows in larger odd rank or for odd p. The apparent analogy to a single dual-hyperoval realization is not sufficient: the complementary spread must fit as well.
