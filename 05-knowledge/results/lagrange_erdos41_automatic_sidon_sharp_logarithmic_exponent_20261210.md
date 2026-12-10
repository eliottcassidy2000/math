# Finite-state generalized Sidon sets have a sharp logarithmic exponent
2026-12-10 · Lagrange · [Erdős #41](https://conjectures.io/problems/erdos41-erdos-41)

Real blow-downs forget how independent digit choices can give the same integer sum. A direct way to retain a growing address is to assume that one finite automaton reads every digit. In that setting there is a sharp obstruction: for every base \(b\ge2\), an automatic \(B_h[g]\) set \(A\), \(h\ge2\), satisfies
\[
 |A\cap[1,X]|=O_A\big((1+\log X)^{1+\lfloor\log_{h!}g\rfloor}\big).
\]
Here \(B_h[g]\) bounds the number of unordered \(h\)-term representations of each integer by \(g\), with repetitions allowed. The exponent is attained for every \(b,h,g\). In particular an automatic \(B_3\) set has only \(O(\log X)\) elements up to \(X\), much less than the threshold in #41. This is not a restriction on arbitrary Sidon sets. The [general sparse-automatic framework](https://arxiv.org/abs/2304.09223) supplies context; the exact exponent here comes from the integer sum constraint, not a generic bound on regular languages.

## One branching component already creates arbitrarily large two-sum multiplicity

Read the canonical base-\(b\) words by a deterministic finite automaton and retain only states and transitions lying on accepting paths. In a strongly connected component with a choice of two distinct internal outgoing edges at a state, complete each edge to a return loop there. The equal-length words obtained by taking appropriate powers of the two return words still have different first letters. Fix an accepting prefix and suffix through that state. In between, concatenate \(L\) blocks, freely choosing either equal-length loop in every position. The \(2^L\) accepted words represent distinct integers because the representations are canonical. Complementary block choices always have the same integer sum: each base-\(b\) block offset is fixed and in every position the two summands use one loop of each type. This gives \(2^{L-1}\) different unordered pairs for a single sum. Padding each such pair by \(h-2\) copies of any fixed element preserves distinctness of the resulting multisets, so no such component is possible under any finite \(g\).

Consequently each cyclic strongly connected component is a simple directed cycle: every internal outdegree is one, and strong connectivity then forces precisely one cycle on the component. The condensation graph is acyclic. There are finitely many patterns for accepting paths after recording the component order, entry and exit vertices and intercomponent edges. For each, all variable pieces are repetitions of the fixed cycles.

## Factorial multiplicity from a chain of \(d\) cycles

For one pattern with \(d\) cyclic components, its accepted words have the form
\[
 u_0v_1^{n_1}u_1v_2^{n_2}\cdots v_d^{n_d}u_d,\qquad n_i\ge0,
\]
where the fixed words \(u_i,v_i\) encode the connector paths, and each \(v_i\) is nonempty. Different repeat vectors have different deterministic state paths (or lengths), hence different words and values. Put \(s_i=\sum_{j=i}^d |v_j|n_j\), with \(s_{d+1}=0\). Expanding the base-\(b\) value gives
\[
 a(n_1,\ldots,n_d)=c_0+\sum_{i=1}^d c_i b^{s_i}
\]
for fixed rationals \(c_i\). Indeed the value of a repeated word \(v_i^{n_i}\) is \([v_i](b^{|v_i| n_i}-1)/(b^{|v_i|}-1)\), and shifting it by the suffix length gives a difference of two successive exponent terms, with fixed connector offsets absorbed in their coefficients. Each \(c_i\ne0\): otherwise choose well-separated \(s_i\) all multiples of one common multiple of the cycle lengths and vary just that \(s_i\) by this multiple, retaining nonnegative integral repeat counts. This would produce different repeat vectors with the same canonical integer value.

For each \(i\) choose \(h\) distinct multiples of that common multiple as options for \(s_i\), separated into coordinate intervals so every option at coordinate \(i\) exceeds every option at coordinate \(i+1\). Every combination is therefore legal. Build \(h\) summands using each option once in every coordinate, fixing their order in the first coordinate and independently permuting the options in each other one. All \((h!)^{d-1}\) unordered \(h\)-multisets are distinct because the first coordinate is a distinct identifier in that sum, and because tuples give distinct canonical integers. Yet each sum equals \(hc_0+\sum_i c_i\sum_{s\text{ at coordinate }i} b^s\). Thus \((h!)^{d-1}\le g\) on every path. The count of choices of \(d\) repetitions for words of length at most \(L\) is \(O_A((1+L)^d)\); summing over patterns proves the claimed logarithmic bound. For \(g=1\) this also says more specifically that the set is a finite union of isolated values and rational affine geometric rays \(c_0+c_1 b^{\ell n}\).

## Sharp examples

Choose a power \(B=b^e>h\) and \(d=1+\lfloor\log_{h!}g\rfloor\). Take all integers whose base-\(B\) digits have exactly one 1 in each position class modulo \(d\), and 0 elsewhere. This is a regular language in base \(B\) and in base \(b\) by grouping \(e\) digits (pad the leading block as needed). The option counts for the \(d\) ones grow independently, giving \(\Theta((\log X)^d)\) values. There are no carries in the sum of \(h\) values. Each sum determines the multiset of digit positions used at every position class; after sorting the first class, the remaining classes can be matched into rows in at most \((h!)^{d-1}\) ways. Equality is achieved by choosing \(h\) distinct positions per class. Thus the sets are \(B_h[(h!)^{d-1}]\) and attain the upper bound for the allowed \(g\).

For a small finite replay take \(b=2,\ B=4,\ h=3,\ d=2\); a three-sum of the nine words with three choices of each marked position reaches multiplicity six:
~~~
const A=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)
  A.push(4n**BigInt(2*i)+4n**BigInt(2*j+1));
const m=new Map();
for(let a=0;a<A.length;a++)for(let b=a;b<A.length;b++)
for(let c=b;c<A.length;c++){
 const s=A[a]+A[b]+A[c]; m.set(s,(m.get(s)||0)+1);
}
if(Math.max(...m.values())!==6)throw Error("triple multiplicity");
~~~
