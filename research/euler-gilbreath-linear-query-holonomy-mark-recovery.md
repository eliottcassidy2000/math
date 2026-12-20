# One count per coset type recovers the component holonomy multiset

The [coset-palette factorization](https://github.com/eliottcassidy2000/math/commit/ba7b397c79e685b3197a665847a8e230b7ca9c37) reconstructs the whole polynomial and then factors it. The reconstruction can instead use **one integer count per nontrivial coset type**, plus one baseline if the component count is not already given. The required palette size is polynomial in the number of vertices for a fixed finite group.

Let there be \(k\) connected components, with holonomy subgroups \(H_C\) up to conjugacy, and take \(M=|\Gamma|\), \(n=|V|\). For a subgroup type \(K\), write \(a_C=|(\Gamma/K)^{H_C}|\), so \(0\le a_C\le M\). Use \(B\) copies of the trivial one-point action and one copy of \(\Gamma/K\), where \(B=1+(nM+1)^2\). The normalized mask count is
\[
 N_K=\prod_C(B+a_C).
\]
The first digit below the leading place gives the *sum* of component marks:
\[
 \left\lfloor N_K/B^{k-1}\right\rfloor-B=\sum_C a_C.
\]
Indeed the omitted positive tail is at most \(\sum_{j=2}^k(nM)^j/B^{j-1}\le (nM)^2/(B-nM)<1\). The case \(k=0\) is vacuous. A palette of \(B\) trivial colors alone gives \(B^k\) if \(k\) is unknown. The original compilation needs only a larger binary bound for copy indices, still \(O_\Gamma(\log(n+2))\) bits; fix this bound once when building the bank, with every query applied to that same bank.

Let \(v_H\) be the multiplicity of subgroup class \(H\). The extracted sum at type \(K\) is \(\sum_H v_H\,|(\Gamma/K)^H|\). Order subgroup classes by increasing order. The coefficient is zero unless \(H\) is conjugate to a subgroup of \(K\), and at equal orders it vanishes unless they are conjugate. The diagonal mark is \(|N_\Gamma(K)|/|K|>0\). Thus triangular elimination recovers every \(v_H\) exactly; the trivial one-point type has sum \(k\) and does not need another query. This reads the same multiset as full factorization but never interpolates a multivariate polynomial. It is a bound on the number of exact count queries, not an efficient algorithm to produce those counts.

The mark sums also have a direct interpretation: choose one component to get a coset color and give the rest trivial colors. A controlled copy-number baseline extracts precisely that one-component contribution while suppressing interference from simultaneous choices. Neither this register nor the previous one reconstructs prime adjacency.
