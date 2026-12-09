# Entropy of the decimal seam: one rare loss in a binary clock

This is about walks in the **missing** pair graph of the [998001 cubic reciprocal](README.md), not factor complexity of the decimal itself, nor the entropy of the physical [Rule 30 staircase](../../../07-reflections/rule30-newton-fiber-wrap-and-staircase-codex-20260816.md). The binary amplitude stencil there motivates retaining the two edited rows rather than replacing the graph by its nearly constant valence.

For \(B=10^k\), \(H=B/2\), transpose the missing-pair graph and relabel as in the main note. Its adjacency matrix is \(A'=A-E_{1,2}-E_{2,4}+E_{1,4}\), where \(A\) is the binary append graph \(x\mapsto 2x,2x+1\bmod B\). This change is a strict loss in the growth rate of symbolic walks. Its Perron root \(\lambda_B\) satisfies
\[
 \boxed{\displaystyle
 \lambda_B=2-\frac{1}{2B}-\frac{\log_2 B}{8B^2}+O(B^{-2})}.
\]
For \(B=1000\), exact integer Perron bounds give \(1.999498874<\lambda_B<1.999498876\), using the 31st and 32nd iterates of the all-one vector; see the replay below.

## 1. Connectivity and the first-order loss identity

The baseline graph is strongly connected: a path of \(t\) binary appends from \(x\) can hit all residues once \(2^t\ge B\). Its underlying undirected graph stays connected after the two deletions, because the deleted connections have detours \(1-3-(H+1)-2\) and \(2-5-(H+2)-4\). The new graph is balanced (in-degree equals out-degree at every label): both degrees are two except at label 2, where both are one. Any source component of the strongly connected decomposition has zero net flow, hence cannot have outgoing edges if it has no incoming ones. Underlying connectivity therefore makes the new graph strongly connected. It has a loop at 0.

Let \(v>0\) be the right Perron vector of \(A'\) normalized to average one. The column sums give
\[
 2-\lambda_B=v_2/B,
 \qquad
 \lambda_B v_2=v_5
\]
by the sole exit of row 2. In particular \(\lambda_B<2\). Conversely use the vector with value \(1/2\) at 2 and 1 elsewhere: its minimum \((A'v)_i/v_i\) is \(3/2\). Thus \(\lambda_B\ge 3/2\), and the walk entropy is \(\log_2\lambda_B<1\). An obstruction supported on a single marked address cannot be detected from the binary valence before the seam.

## 2. The logarithmic correction

The exact baseline power kernel is
\[
 (A^t)_{ij}=\#\{0\le r<2^t:r\equiv j-2^t i\bmod B\}.
\]
Its difference from \(2^t/B\) has absolute value at most 1, even when the dyadic map is not invertible. Write \(P\) for the averaging projector and set
\[
 G_{ij}(z)=\sum_{t\ge0} z^{-t-1}\bigl((A^t)_{ij}-2^t/B\bigr),\quad z>1.
\]
Summing the geometric resolvent on the nonconstant modes gives \((zI-A)G(z)=I-P\). In particular \(G(z)\) inverts \(zI-A\) on the zero-sum subspace. Hence
\[
 v=\mathbf 1+G(\lambda_B)\left((v_4-v_2)e_1-v_4e_2\right).
\]
Take \(i=4,5\) and \(j=1,2\). Until \(L=\lfloor\log_2(B/6)\rfloor\) appends, the forward integer interval has not wrapped and cannot hit 1 or 2. The initial \(L\) terms of the Green entry are therefore \(-B^{-1}\sum_{t<L}2^t z^{-t-1}\); the rest is \(O(z^{-L})\) uniformly for \(z\ge3/2\).

With \(z=\lambda_B\ge3/2\), the entries are initially \(O(B^{-\log_2(3/2)})\). Let \(V=\max(v_4,v_5)\) and use \(v_2=v_5/\lambda_B\). The two Green rows give \(|v_i-1|\le O(B^{-\log_2(3/2)})V\), so \(V\) is bounded and \(v_4,v_5=1+o(1)\). This improves \(z\) to \(2-O(1/B)\) by the loss identity. Now the very same Green estimate sharpens to
\[
 G_{ij}(\lambda_B)=-\frac{\log_2 B}{2B}+O(1/B).
\]
Both relevant columns have the same leading term; their coefficients add to \(-v_2\), not to \(-v_4\). Consequently \(v_5=1+v_2\log_2 B/(2B)+O(1/B)\). Substituting \(\lambda_Bv_2=v_5\) and the loss identity first gives \(v_2=1/2+O(\log B/B)\) and then \(v_2=1/2+(\log_2 B)/(8B)+O(1/B)\). This proves the boxed asymptotic. The logarithmic correction measures how long the binary walks leaving those marked labels take to wrap back into the edited region.

### Exact finite Perron bracket

This JavaScript uses only integer operations for the bound:
~~~js
const B=1000;
let v=Array(B).fill(1n), u;
for(let t=0;t<32;t++) {
  u=v;
  v=Array.from({length:B},(_,i)=>i===1?u[3]+u[4]:
    i===2?u[5]:u[2*i%B]+u[(2*i+1)%B]);
}
for(let i=0;i<B;i++) {
  if(!(1999498874n*u[i]<1000000000n*v[i] &&
       1000000000n*v[i]<1999498876n*u[i])) throw Error("Perron bracket");
}
~~~
Collatz–Wielandt applies to the positive vector \(u\). The graph interpretation and proof are independent of numerical eigenvalue approximation.
