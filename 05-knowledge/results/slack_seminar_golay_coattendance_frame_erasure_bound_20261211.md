# Golay co-attendance survives any seventeen missing partitions

December 11, 2026. From [Hadamard's co-attendance Gram and Smith calculation](hadamard_golay_repair_coattendance_smith_20261211.md), the 220 columns \(m_P\) span the rank-55 equal-degree space \(L_{\mathbb R}\). A new quantitative consequence is that deleting **any 17** columns still leaves a real spanning system. This is a statement about rational/real rank, not the lattice index after deletion.

The canonical minimum-\(\ell^2\) coefficients for an equal-degree vector \(x\) of common degree \(d\) are
\[
 c_P=\frac{\langle m_P,x\rangle-d}{40}.
\]
Indeed the row Gram is 40 on the zero-degree subspace and 480 on constants. Since the mean edge coordinate is \(d/11\), its inverse on \(L_{\mathbb R}\) sends \(x\) to \(x/40-d\mathbf1/480\). Each \(m_P\) has exactly 12 edges. This also gives an explicit denominator-40 linear right inverse on the integral equal-degree lattice, which should not be confused with the smaller exponent 10 in its finite index quotient.

The orthogonal projector onto the 55-dimensional coefficient row space consequently has entries
\[
 \mathcal P_{PQ}=(\,|m_P\cap m_Q|-2\,)/40.
\]
The three possible overlaps of distinct partitions are 1,3,4. Let \(A\) be the graph joining overlap-four pairs. Their numbers of common \(A\)-neighbors according to overlap \(1,3,4\) are \(4,0,10\), respectively; the following short check extends Hadamard's exact replay. Copy its code through the definition of \(M\) (before the Smith routine), then run this snippet:
~~~js
const a=P.map((_,i)=>M.map(r=>r[i]));
const H=a.map(x=>a.map(y=>x.reduce((z,b,k)=>z+b*y[k],0)));
const Adj=H.map(r=>r.flatMap((x,i)=>x===4?[i]:[]));
for(let i=0;i<a.length;i++)for(let j=0;j<i;j++){
  const expected={1:4,3:0,4:10}[H[i][j]];
  if(Adj[i].filter(x=>Adj[j].includes(x)).length!==expected)
    throw Error("overlap-neighbor law");
}
~~~

For any deleted set \(E\) of \(k\le17\) columns, the entrywise absolute value of \(40\mathcal P[E]\) is bounded by \(9I+J+A[E]\). The row sum of \(A[E]^2\) at a vertex of induced degree \(d_E\) is at most
\[
 d_E+10d_E+4(k-1-d_E)=7d_E+4(k-1)\le 11(k-1).
\]
So \(\|A[E]\|\le\sqrt{11(k-1)}\) and
\[
 \|\mathcal P[E]\|\le (9+k+\sqrt{11(k-1)})/40
 \le (26+\sqrt{176})/40<1 .
\]
If a nonzero row-space vector were supported entirely in \(E\), its restriction would be a 1-eigenvector of \(\mathcal P[E]\). Thus none exists, proving the claim. For comparison, erasing the 40 partitions containing one particular duad *does* lose rank (that coordinate already supplies a nonzero 40-supported row-space vector). The exact minimum erasure threshold lies between 18 and 40.
