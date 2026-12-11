# Sparse digit tensors force entropy, not just high formal bond rank

**PROVED.** In the bounded ordered sum multiplicity setting of [the arbitrary-order product-overlap bound](heraclitus_erdos40_multicut_signed_tree_tensor_all_multiplicities_20261211.md), let \(\psi={\bf1}_A/\sqrt{|A|}\). At any partition into a bounded number of sufficiently small digit blocks, every unit vector \(\phi\) of fixed positive squared overlap with \(\psi\) has a linear sum of marginal von Neumann entropies across those blocks. This includes signed or complex approximations. Thus putting almost all the Schmidt-spectrum mass into a tiny effective subspace cannot evade the obstruction by increasing formal rank. A weighted graph version uses total logarithmic bond capacity across the edges between blocks; no degree bound or separator-vertex proxy is required.

## An entropy lemma from the product witness

For any normalized multipartite vectors \(\psi,\phi\), suppose
\[
 \sup_{u_i:\|u_i\|=1}|\langle\psi,\bigotimes_i u_i\rangle|\le a,\qquad
 |\langle\psi,\phi\rangle|^2=F .
\]
In each block choose an eigenbasis of the reduced state of \(\phi\). The squared product-basis amplitudes of \(\psi,\phi\) give probability laws \(P,Q\), and every atom of \(P\) is at most \(a^2\). Let \(S\) be the \(M\) largest atoms of \(Q\), where \(1\le M\) is below the total dimension. Cauchy–Schwarz on \(S\) and its complement gives
\[
 \sqrt F\le\sqrt{P(S)Q(S)}+\sqrt{P(S^c)Q(S^c)}
            \le a\sqrt M+\sqrt{Q(S^c)}.
\]
Every atom of \(Q\) off \(S\) is at most \(1/M\). Also, the marginal outcome entropies of \(Q\) equal the corresponding von Neumann entropies \(S(\phi_i)\), since the bases diagonalize those reduced states. Hence the following finite inequality holds, with natural logarithms:
\[
 \sum_i S(\phi_i)\ \ge H(Q)\ \ge\
       (\sqrt F-a\sqrt M)_+^2\log M.
\]
Equivalently any product measurement has a fixed share of the approximation's mass outside every list of \(M\ll a^{-2}\) outcomes; choosing marginal eigenbases specifically converts this into entanglement entropy. No cancellation or condition number hypothesis is needed.

For \(|A|\ge b^{n/2-o(n)}\) and fixed ordered sum multiplicity \(R\), the cited proof gives \(a\le \exp(-\gamma n+o(n))\), \(\gamma>0\), whenever block count is bounded and each block is at most \(n/(8(1+\lfloor\log_2 R\rfloor))\). Take \(\log M=(2\gamma-o(1))n\), with the subtracted \(o(n)\) large enough to make \(a\sqrt M=o(1)\). For \(F\) bounded below this yields
\[
 \sum_i S(\phi_i)\ \ge\ 2\gamma F n-o(n).
\]
If an unnormalized network tensor \(W\) satisfies \(\|W-\psi\|^2\le\eta<1\), its normalized ray has \(F\ge1-\eta\), since orthogonal projection of \(\psi\) onto that ray is the optimal approximation on it.

## Heterogeneous bond capacities and overlapping cuts

Partition a finite tensor graph into vertex blocks (cycles and vertices of large degree are permitted), and group open digit legs by their blocks. One can also use blocks that are disconnected. Let \(d_e\ge1\) be the dimension of a bond on an interblock edge \(e\). At each block, contract its interior at every fixed tuple of boundary indices. Its physical factor lives in the span of at most \(\prod_{e\text{ leaving block}}d_e\) resulting vectors. Its reduced entropy is at most the log of this dimension. Equivalently the tensor lies in a product subspace of dimension at most \(\prod_{e\text{ interblock}}d_e^2\). Thus for every digit-balanced partition in the small-block regime,
\[
 \sum_{e\text{ interblock}}\log d_e \ \ge\ \gamma n+\tfrac12\log(1-\eta)-o(n)
\]
by applying the original product-overlap estimate to a product orthonormal basis of that subspace and projecting \(\psi\). This weighted edge formulation refines the vertex-separator boundary argument from the seminar: a high-degree hub is charged for the actual bonds crossed, while a dimension-one wire is free. The entropy lemma additionally constrains approximants which do not come with an explicit bond graph.

For any family of such partitions with uniformly bounded block count, assign nonnegative weights \(\lambda_j\), with \(\sum_{j:e\text{ crosses }j}\lambda_j\le1\) for every edge. Summing the individual lower bounds gives
\[
 \sum_e\log d_e\ \ge\ (\gamma n-o(n))\sum_j\lambda_j
\]
at fixed \(\eta<1\) (take the uniform \(\gamma\) for that block-count bound). This is a cut-packing lower bound on total information capacity, not merely its maximum bond. Nothing here bounds arbitrary circuits, or settles the existence of the underlying dense bounded-representation family.

### A positive fraction of the bonds in a digit-ordered chain are exponentially large

This packing bound is stronger than just a maximum-bond bound. Take one physical digit per vertex of a path, in any fixed order along the path. Let \(L=\lfloor n/(8(1+\lfloor\log_2R\rfloor))\rfloor\). For each of the \(L\) residue classes, cut all edges whose indices lie in that class modulo \(L\), indexing an edge by the number of vertices before it. Each resulting partition has at most \(1+\lceil n/L\rceil\) blocks, each of size at most \(L\). The cuts are edge-disjoint as the residue varies. Consequently
\[
 \sum_e\log d_e=\Omega_{b,R,\eta}(n^2),
\]
and in fact \(\Omega_{b,R,\eta}(n)\) **distinct bonds** have dimension \(\exp(\Omega_{b,R,\eta}(n))\): in each residue class a bounded number of bonds must together supply linear log-capacity, hence at least one is individually that large. No claim about a particular middle bond is needed; indeed one cut can have rank one.

## Replay

The finite entropy inequality is analytic. The following deterministic numerical check independently tests the intermediate top-list inequality for 127 pairs of explicit probability amplitude vectors, including imperfect overlaps. Taking the vectors entrywise nonnegative maximizes the overlap for given squared amplitudes.

```js
let checked=0;
for(let k=1;k<=127;k++){
 const n=8+k%17;
 function norm(x){let z=x.reduce((s,t)=>s+t,0);return x.map(y=>y/z)}
 const p=norm(Array.from({length:n},(_,i)=>1+(i*i+13*k*i+11)%47));
 const q=norm(Array.from({length:n},(_,i)=>1+(k*k+3*i*i+7*k*i)%61));
 const a=Math.sqrt(Math.max(...p)),root=p.reduce((s,x,i)=>s+Math.sqrt(x*q[i]),0);
 const H=q.reduce((s,x)=>s-x*Math.log(x),0);
 for(let m=1;m<n;m++){
  const lo=Math.max(0,root-a*Math.sqrt(m))**2*Math.log(m);
  if(H+1e-12<lo)throw Error([k,m,H,lo]);
 }
 checked++;
}
console.log({checked});
```
