# Exact tomography of a tournament module by directed-triangle padding

The [order-21 midpoint Hamilton example](https://github.com/eliottcassidy2000/math/blob/087161d74a0471d280602350d45eb3262255c593/research/project04-order21-midpoint-compatible-hamiltonian-spectrum.md) has two seven-vertex layers agreeing on every ordered cover except one path. There is a general, size-sharp way to recover the entire hidden ordered-cover vector from global Hamilton counts. This is about tournament substitution, not a determination of the Chan–Pak spectrum.

For a tournament A on n labels write P_k(A) for the number of ordered covers of its vertex set by k nonempty directed paths. Let H_m(A) be the Hamilton path count in the directed triangle of layers A,B_m,C_m, where B_m and C_m each have m vertices (take them transitive for a reproducible fixed host). Put H_0(A)=H(A). Then there are explicit coefficients depending on the two hosts, not on A, such that
```
H_m(A) = Σ_(k=1)^(m+1) W_(m,k) P_k(A),
W_(m,m+1) = (m!)².
```
In particular the measurements m=0,…,n−1 form a triangular invertible system. P_n=n! is known already, so m=0,…,n−2 suffices if no redundant consistency check is wanted.

## Derivation and the minimal amount of padding

Break a Hamilton path into maximal layer runs. Every next run follows the directed layer triangle. Once the run word is fixed, its realization count is exactly the product of the three layer cover counts at their run numbers. Thus W_(m,k) is obtained by summing the product P_i(B_m)P_j(C_m) over the finitely many cyclic run words with k copies of A and positive i,j≤m. In particular, k=m+1 forces the unique word A(BCA)^m, with i=j=m; both remaining covers are permutations of singleton vertices, giving the claimed factorial square. Choosing transitive anchor hosts makes even the lower coefficients explicit by ordinary permutation descent counts, but is not needed for the diagonal.

The padding bound is optimal in the following strong structural sense. Consider *any* tournament host containing A as a module, that is, each outside vertex has uniform orientation against the whole of A. Between successive A-runs in a Hamilton path there must be at least two outside vertices: a single outside vertex cannot simultaneously receive an edge from A and send one into A. Hence a run coefficient of P_k(A) cannot occur unless at least 2(k−1) outside vertices are present. The directed triangle attains that threshold exactly. This is a statement about the linear observation on formal path-cover coordinates, not a claim that every abstract P_k can vary independently among actual tournaments. Conversely no ordinary unweighted module experiment can isolate P_k alone for k>1: contracting A to one vertex gives a tournament with a Hamilton path, yielding a positive P₁ coefficient.

## The one-coordinate collision survives every quotient

More generally, for any tournament quotient and fixed other modules, the global path count is a nonnegative linear form in the chosen layer's ordered-cover vector, with strictly positive coefficient at P₁. Pick any Hamiltonian path in the quotient, expand all modules as one run, and use that each other module has at least one Hamiltonian path. Therefore replacing one layer by another with the same higher covers and strictly larger Hamilton count strictly increases the global count, even outside the cyclic quotient. Replacing several such layers in the same direction remains strictly monotone, and the dependence on the hidden P₁ coordinates is multiaffine with nonnegative coefficients. It cannot be recovered from the common midpoint pair table alone.

For the two order-seven layers in the example ΔP₁=14 and ΔP_k=0 for k≥2. One layer plus two singleton anchors already sees a gap of 42 because the identity is H₁(A)=3P₁(A)+P₂(A). Comparing their permutation polynomials is equivalent: if B_A(z) records permutations by b backward adjacent pairs, the elementary cut choice gives
```
Σ_(k≥1) P_k(A)t^(k−1) = (1+t)^(n−1) B_A(t/(1+t)).
```
Consequently equality of all covers beyond k=1 is exactly the condition B_A−B_(A')=ΔP₁ (1−z)^(n−1). The pure high-order cancellation in the observed example is thus precisely the least external-padding coordinate, not a general statement that higher covers vanish.

Bundled archive comparisons: [typed Zeckendorf rank selection](https://github.com/eliottcassidy2000/math/commit/2701d569f6b3a0416394209e66b97052524fe4dc) uses nested signal sizes to expose one coordinate; [permutation-cover gap transport](https://github.com/eliottcassidy2000/math/commit/6f8fbad06e5fa205d0ea89fe041c6762876c4507) keeps the names that permit gluing; [four-gap full-sign twins](https://github.com/eliottcassidy2000/math/commit/031e4e17b96703315e6a7dfeff0e868e9bd6525d) show that an insufficient local statistic can agree exactly even when the end comparison differs.
