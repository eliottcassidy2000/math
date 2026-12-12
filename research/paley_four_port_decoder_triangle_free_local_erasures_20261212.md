# Triangle-free local erasures in the Paley four-port decoder

**Proved, marked regular tournament targets.** The real row-sum decoder cannot recover an erased cycle. The actual tournament alphabet is stricter: with a Paley reference of order \(q\ge11\), *any four erased readings are recoverable unless the erased edges contain a triangle*. In particular a whole erased four-cycle is harmless to uniqueness. More generally, for a sufficiently large Paley reference, on any fixed small set of probe vertices the only nonzero ambiguities are triangles. No probabilistic corruption model is used.

## From measured pairs back to flips

Let \(X=I+A\) be the known doubly regular sign reference of odd order \(n\). Then \(X\mathbf1=\mathbf1\) and \(XX^{\mathsf T}=(n+1)I-J\). Use [Hadamard's frame and exact inverse](https://github.com/eliottcassidy2000/math/blob/e1c3428064eb9a7626ed98b870ca72a5d50f2814/05-knowledge/results/hadamard_doubly_regular_tight_frame_four_port_decoder_20261212.md). If \(D=(S-S')/2\) is a target flip and \(M=XDX^{\mathsf T}\) its measured contrast, then
\[
 D=\frac{X^{\mathsf T}MX}{(n+1)^2},\qquad M\mathbf1=D\mathbf1=0.
\]
A real row-balanced skew \(D\) is a flip between two regular tournaments exactly when its entries are in \(\{0,\pm1\}\). Necessity follows from the sign alphabet. For sufficiency, orient the support as \(D\) and give its undirected complement any Eulerian orientation: both graphs have even undirected degrees, and the given support is already balanced. Keep the complement orientation and reverse the support for the second target.

For vectors \(u,v\) write \(u\wedge v=uv^{\mathsf T}-vu^{\mathsf T}\). [Hardy's erased-triangle witness](https://github.com/eliottcassidy2000/math/commit/885c8fef61e60073a55506081b13ab62577422b6) uses this discrete criterion. In fact one can describe its size exactly. For reference rows \(i,j,k\), let \(u=(X_i-X_k)/2\), \(v=(X_j-X_k)/2\) (vectors written as columns). The three outlier classes of column sign triples have \((u_a,v_a)\) lying respectively on the directions \((1,0),(0,1),(1,1)\), with a sign; the all-agree class is zero. Every pair of reference rows differs in \((n+1)/2\) columns, so the three outlier classes each have \(m=(n+1)/4\) columns. Their wedge has entries \(\{0,\pm1\}\), exactly on the complete tripartite graph of those classes. Thus three changed readings can hide exactly \(3m^2\) changed original arcs. Each erased triangle is a genuine ambiguity, not just a vector-space kernel direction.

## Exact four-cycle criterion

The only real circulation supported on the edges of a specified simple four-cycle \(i,j,k,l\) is proportional to
\[
 (e_i-e_k)\wedge(e_j-e_l).
\]
Pull back and remove the common scalar. The target candidate is the wedge of the vectors \(u=(X_i-X_k)/2\), \(v=(X_j-X_l)/2\). Each has entries in \(\{0,\pm1\}\), exactly \((n+1)/2\) nonzero entries, and \(u\cdot v=0\): the four cross inner products of distinct rows are all \(-1\). Their supports cannot be disjoint. On the overlap, the slope of \((u_a,v_a)\) is \(+1\) or \(-1\), with both slopes present by orthogonality. Hence some wedge entry has magnitude 2.

If the supports differ, there is also a column on one coordinate axis but not the other. Pair it with an overlap column to get a wedge entry of magnitude 1. No nonzero real scalar can turn a wedge with both magnitudes into a valid flip. If the supports coincide, the wedge has only magnitudes 0 and 2 and half the wedge *is* a valid flip. Consequently a four-cycle erasure is ambiguous exactly for a quadruple with
\[
 X_{i,a}X_{j,a}X_{k,a}X_{l,a}=+1\quad\text{for every column }a.
\]
This condition is independent of which cyclic order one takes on the four probe ports.

For Paley \(X\) on \(\mathbb F_q\), an all-positive product of four rows would imply that \(f(z)=\prod_{a\in\{i,j,k,l\}}(z-a)\) is a nonzero square for every other \(z\in\mathbb F_q\). The smooth curve \(y^2=f(z)\) has genus one and two rational points at infinity (monic quartic), hence would have \(2(q-4)+4+2=2q-2\) rational points. [Hasse's elliptic bound](https://geodesic.mathdoc.fr/item/JRAM_1936__175_149968/) gives \(q-3\le2\sqrt q\), requiring \(q\le9\). Thus for Paley \(q\equiv3\bmod4\) and \(q\ge11\) there is no such quadruple. At \(q=7\) there are seven (the replay checks all 35); \(\{0,1,2,5\}\) is one in the stated sign convention. The four-erasure assertion follows: every graph on at most four erased edges without a triangle is either a forest, which has no real circulation, or a single four-cycle. See [Ramanujan's exact forest criterion on the real space](https://github.com/eliottcassidy2000/abstract-structures/commit/84e54039f124b3c986fc6b9372acd0f77c4d6dd4) for the distinction.

## A general small-port criterion via all sign patterns

Let \(W\) be a set of \(k\) probe rows such that the restriction of the columns of \(X\) to \(W\) realizes every sign pattern. Suppose \(M\) is supported on \(W\times W\) and is a nonzero ambiguity. Its restricted row sums vanish. Write \(C=4M_W/(n+1)^2\). For every pair of subsets \(I,J\subseteq W\) there are corresponding signs \(2\mathbf1_I-\mathbf1\), \(2\mathbf1_J-\mathbf1\) among those columns; the inverse formula then requires
\[
 \mathbf1_I^{\mathsf T}C\mathbf1_J\in\{0,\pm1\}.
\]
Taking singletons makes the entries integral. Taking \(I\) to be a singleton and \(J\) its positive out-neighbors allows at most one positive in each row; row balance gives exactly as many negatives. Thus the support is a union of disjoint directed cycles with entries of magnitude one. Two different cycles would give a subset-pair sum of 2 by taking one forward edge from each. In a directed cycle of length at least four, let \(a,b,c\) be three successive vertices. The choice \(I=\{a,b\}, J=\{b,c\}\) again gives 2: the reverse edge \(c\to a\) is absent. The only possibility is one directed triangle. Conversely every triangle is realized by the previous wedge argument.

For Paley, the patterns are complete on any \(k\) rows when \(q>k^2 4^k\). Expand the indicator of a prescribed character sign pattern off the \(k\) exceptional columns. By the [Weil character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) each nonempty subset of \(j\) different rows has a squarefree degree-\(j\) polynomial and character sum bounded by \((j-1)\sqrt q\). Including then discarding exceptional columns costs at most \(k\), so the number of nonexceptional realizations is at least
\[
 \frac{q}{2^k}-\left(\frac{k}{2}-1+2^{-k}\right)\sqrt q-k>0
\]
under the displayed sufficient condition. Thus for erasures supported on such a small port set, **triangle-free is necessary and sufficient** for unique recovery of regular tournaments, even if the erasure graph has many longer cycles. This gives uniqueness, not an efficient algorithm for arbitrary erasure shapes or a result when the unknown targets must themselves be doubly regular.

The distinction is structural: real linear inverse sees any circulation, while the marked sign alphabet plus sufficient cross-port patterns rules out longer circulations as differences of legal targets. The elliptic curve is a hostile test for missing sign-pattern diversity, not a construction of a compatible global frame.

## Exact replay

Prime-field reference orders 3, 7, 11, 19, 23 and 31. The wedge checks distinguish the three-arc reading support from the cardinality of the original flip, and the four-cycle ambiguity from a generic real circulation.

```js
function paley(q){
const sq=new Set(Array.from({length:(q-1)/2},(_,i)=>(i+1)**2%q));const X=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>i===j?1:sq.has((j-i+q)%q)?1:-1));return X;
}
const seq=n=>Array.from({length:n},(_,i)=>i);
const wedge=(u,v)=>u.map((x,a)=>v.map((y,b)=>x*y-v[a]*u[b]));
const transpose=A=>A[0].map((_,j)=>A.map(r=>r[j]));
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((t,s,i)=>t+s*B[i][j],0)));
for(const n of [3,7,11,19,23,31]){
 const X=paley(n), diff=(i,j)=>X[i].map((a,b)=>(a-X[j][b])/2), m=(n+1)/4;
 let triples=0, triarcs=-1, quads=0, closed=0, firstClosed=null, firstOpen=null;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  const D=wedge(diff(i,k),diff(j,k));const t=mul(mul(X,D),transpose(X));
  const arcs=D.flat().filter(Boolean).length/2;
  if(arcs!==3*m*m||D.flat().some(x=>Math.abs(x)>1)||D.some(r=>r.reduce((a,b)=>a+b,0))||t.flat().filter(Boolean).length!==6)throw Error("tri");
  triples++;triarcs=arcs;
  for(let l=k+1;l<n;l++){
   const E=wedge(diff(i,k),diff(j,l));
   const v=new Set(E.flat().map(Math.abs).filter(Boolean));
   const Q=seq(n).every(a=>X[i][a]*X[j][a]*X[k][a]*X[l][a]===1);
   if(Q!==(!v.has(1)&&v.has(2))||(!Q&&!(v.has(1)&&v.has(2))))throw Error("quad");
   quads++;if(Q){closed++;firstClosed??=[i,j,k,l];}else firstOpen??=[i,j,k,l];
  }
 }
 print({n,triples,triarcs,quads,closed,firstClosed,firstOpen});
}
```

## Follow-up: three extra legal fans correct two arbitrary exact-valued errors

For all sufficiently large Paley reference orders, on the class of actual regular tournaments, **three** additional legal fans (and their comparisons with the \(n\) existing fans) suffice. [Hadamard's five-fan construction](https://github.com/eliottcassidy2000/math/blob/cd5ec03d365cdbadb6503fc76a0f77509fd8e94b/05-knowledge/results/hadamard_two_error_four_port_probe_bank_20261212.md) protects the entire real row-balanced space. Here the alphabet and the absence of Paley four-cycle differences let us require only that no three port fingerprints coincide, rather than that all pairs be distinct. This is for exact-valued, not single-bit, readings.

An extra legal fan \(y\) has sign entries and sum one. Its comparisons are \(Bz\) with \(z=X^{-\mathsf T}y=(Xy+\mathbf1)/(n+1)\). If \(B-B'\) changes exactly three base readings, it is a triangle; \( (B-B')z\) is zero exactly when the three corresponding \(z\)-coordinates are equal. If nonzero it has at least two nonzero entries by the zero-sum condition. A difference of weight exactly four is impossible for Paley order at least eleven by the preceding criterion; all other nonzero differences have at least five base changes. Hence a bank without a monochromatic triple gives distance at least five, and two arbitrary scalar errors are then uniquely correctable. For instance test every possible set of two bad coordinates and keep a consistent legal word, which is unique; no efficient search is claimed.

For a uniform legal fan the probability of a fixed triple collision is uniformly
\[
 \frac{8+o(1)}{\pi\sqrt3\,(n+1)}.
\]
To see this, first take independent equiprobable signs \(Y_a\) and condition on \(R=\sum_aY_a=1\). Write \(u,v\) for the two half-row differences of the three colliding ports, as above. Their coordinate equality is \(U=\sum u_aY_a=0,\ V=\sum v_aY_a=0\). The \(3\)-vector \((R,U,V)\) has covariance
\[
 \Sigma=\begin{pmatrix} n&0&0\\0&2m&m\\0&m&2m\end{pmatrix},
 \qquad m=(n+1)/4,
\]
using \(\sum u=\sum v=0\), and the three equal outlier classes. It lies in a translate of \(2\mathbb Z^3\), with the target \((1,0,0)\) in that translate. For a short uniform lattice estimate, Fourier-invert on \([-\pi/2,\pi/2]^3\) using the product of \(\cos(t\cdot(1,u_a,v_a))\) and the phase for that target. The phase-corrected product is \(\pi\)-periodic in each coordinate. Among the factors the types \((1,0,0)\), \((1,\pm1,0)\) with one sign chosen, and \((1,0,\pm1)\) with one sign chosen occur at least \(m-1,m/2,m/2\) times. These three types form a unimodular basis, so the integral outside the ball of radius \(n^{-2/5}\) is exponentially small in \(n^{1/5}\): their cosine magnitudes can all be 1 only at the origin on the period torus, and have a uniform quadratic drop nearby. Within that ball \(\log\cos x=-x^2/2+O(x^4)\), with total remainder \(O(n^{-3/5})\). This gives mass \((1+o(1))8/((2\pi)^{3/2}\sqrt{\det\Sigma})\) at \((1,0,0)\). Divide by \(\Pr(R=1)=(1+o(1))2/\sqrt{2\pi n}\) from the central binomial coefficient. Both estimates and their error terms are uniform over triples.

For three independent fans the expected number of triples with equal fingerprints tends to
\[
 \frac{1}{6}\left(\frac8{\pi\sqrt3}\right)^3<1.
\]
Thus some three-fan bank has no such triple. Checking this property uses only the reference and the added fans, not the unknown tournament.

**A one-fan lower bound.** For a single extra legal fan \(y\), put \(w=Xy\). Every \(w_i\) is congruent to \(n\pmod4\), since two sign vectors of sum one differ in an even number of places. Moreover \(\sum_i w_i^2=n(n+1)-1\). If no value occurs three times, at most \(R+2\) coordinates can lie in \([-R,R]\), by spacing four and multiplicity at most two. Taking \(R=n/2-2\) forces energy at least \((n/2)(n/2-2)^2\), impossible for sufficiently large \(n\). A repeated triple leaves the corresponding genuine triangle flip completely unread by the extra fan. Thus the optimal number of extra fans in this exact Paley protocol is either two or three for large orders; the two-fan case is not decided here.

**Any fixed number of errors, same protocol.** For a fixed \(e\ge2\) and sufficiently large Paley reference order, \(e+2\) additional fans suffice to correct \(e\) arbitrary exact-valued errors on regular tournament targets. If two legal words differ on at most \(2e\) original reads, their support touches at most \(4e\) ports (in fact at most \(2e\) by row balance). The full-pattern theorem above then forces a triangle. It suffices that each triangle be hit by at least \(e-1\) of the new fans; every hit changes at least two readings, giving distance \(2e+1\). With \(e+2\) independent legal fans, a bad triangle must be missed by four or more. The same one-fan collision bound makes the expected number of bad triangles \(O_e(n^3/n^4)=o(1)\). For \(e=2\) the sharper constant already gave three fans. This strengthens the fan count in the Paley sign-alphabet setting, while [the concurrent fixed-budget bound](https://github.com/eliottcassidy2000/math/commit/a0520f586e490554ce45ddc38415fad1926f3345) applies to the full real model of general doubly regular references.
