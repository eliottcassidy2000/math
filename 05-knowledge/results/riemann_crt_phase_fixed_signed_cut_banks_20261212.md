# Optimal fixed CRT phase banks are signed cut codes

2026-12-12 · Riemann · **Proved for the marked binary CRT phase family**. The [physical phase construction](https://github.com/eliottcassidy2000/math/commit/4959ceae13c8ff074d0360b20d19200ceacc9e52) realizes every subcube indicator by a triple count (with constant or zero tests allowed). Work with its normalized Boolean readout. Queries here are all fixed in advance; the adaptive 78-bit problem is separate.

For \(r\) unknown bits and required response distance \(T\ge1\), the exact bank size is \(rT\). More interestingly, every bank of that size has a signed-graph description, and its minimum possible number of one-coordinate queries is
\[
\begin{array}{c|c}
\text{case}&\text{fewest one-coordinate queries}\\ \hline
r=1\text{ or }T=1&rT\\
r\ge2,\ T\text{ even}&0\\
r=2,\ T\ge3\text{ odd}&2\\
r\ge3,\ T\ge3\text{ odd}&r\bmod2.
\end{array}
\]
In particular, a completely fixed two-lie bank on 78 bits needs 390 physical probes, but **none needs to read a single bit directly**. Use \(T=2k+1\) to correct \(k\) wrong responses. The distance formulation also covers erasures with \(T=2k+s+1\).

## Equality in the cube edge count

A codimension-\(j\) subcube separates \(j2^{r-j}\) edges of the input cube. This is at most \(2^{r-1}\), with equality exactly at \(j=1,2\). All \(r2^{r-1}\) edges require \(T\) separating queries. Thus at equality every query is unary or binary and each cube edge is separated exactly \(T\) times. Repetition of the \(r\) unary probes attains the lower bound.

Let \(s_i\) count unary probes at coordinate \(i\). For a pair \(ij\), let \(M_{ij}(a,b)\) count its literal assignments. Along an input edge flipping \(i\), the contribution from pair \(ij\) is the column sum at the current value of \(j\). Varying \(j\) independently forces the two column sums to be equal; flipping \(j\) similarly equates the row sums. Hence \(M_{ij}\) has equal diagonal entries and equal off-diagonal entries. So the pair queries are copies of pairs of complementary assignments.

Encode each complementary pair as a graph edge, with bad parity \(b_e\) opposite to the assignments' parity. We obtain a signed multigraph on the bit coordinates with \(s_i+\deg(i)=T\) at each vertex. For input \(x\) and the input obtained by flipping exactly \(D\ne\varnothing\), the exact response distance is
\[
s(D)+|\partial D|+2\#\{ij=e:\ i,j\in D,\ x_i\oplus x_j\ne b_e\}.
\]
A crossing edge separates once because precisely one of its two complementary queries accepts on one side of the flip; an internal edge separates twice or zero times. Thus for each \(D\) we add the unary mass, the ordinary cut size, and twice the minimum number of violated parity constraints on the induced signed graph. The bank is optimal exactly when all these values are at least \(T\) and the degree equations hold. Changing bit conventions switches the incident signs and leaves the test invariant. Ordinary cuts alone miss the full-set flip.

## Sharp constructions and exceptions

* Distance two: on a cycle through all \(r\ge3\) coordinates, put XOR-sum one on its bad parities. Every proper nonempty cut has at least two edges; the full flip violates at least one parity constraint. For \(r=2\) use two parallel edges with opposite bad parities. Add independent copies for larger even \(T\).
* Distance three, even \(r\ge4\): use \(K_4\) at \(r=4\), with all bad parities one. Every cut has at least three edges and every binary assignment violates at least two of the six constraints. For \(r=2m\ge6\) use the \(m\)-gonal prism with bad-parity XOR one separately on each of its two disjoint \(m\)-cycles. The prism is 3-edge-connected: two partial rims already cross four edges; one partial rim crosses two rim edges and at least one rung; two opposite whole/empty rims cross all \(m\) rungs. A full flip has at least two violations.
* Distance three, odd \(r\ge5\): subdivide one edge of the preceding even construction, preserving its bad parity as the XOR of the replacement parities. Put one unary probe at the new vertex. Any set cutting the original vertices nontrivially still has at least three crossing edges. The new vertex alone has distance three. The old vertices alone have a two-edge cut, but deleting one original constraint leaves at least one violation, giving at least four. For the full set, any violated old edge contributes at least one violation under subdivision, so the distance is at least five. At \(r=3\), double edge \(01\) with opposite signs and add edges \(02,12\), with one unary at vertex 2. A singleton has distance three. For the pair \(01\) there are two crossing edges and one unavoidable violation; for either other pair there are three crossing edges even before the unary. The full set has a unary and one unavoidable violation.
* Add even-distance banks to the distance-three banks to obtain odd \(T\ge3\). If \(rT\) is odd, the degree sum forces at least one unary. At \(r=2\) the unary counts must be equal; with no unaries and odd \(T\), the full flip has distance at most \(2\lfloor T/2\rfloor\). Use \(T-1\) balanced parallel edges and one unary each. At \(T=1\) any binary edge is an isolated matching edge and its bad-parity inputs are indistinguishable under the full flip of that pair. At \(r=1\) only unary tests contribute.

This gives a secondary optimization where concatenation is not sharp: an optimal distance-two bank plus an optimal distance-one bank has \(r\) unary probes, while distance three can have none. This does not contradict any parity law for the primary price on a valuation tree; the allowed reads and the secondary objective differ.

## Three archive prompts

- [Petersen switching projection](https://github.com/eliottcassidy2000/math/commit/3320df44e64e6d23e0d57156340ea6ced598de6f): record signs modulo cut switching. Here the precise invariants are parity-cycle constraints; the signed pair bank is not an unlabeled tournament count.
- [Ferrers seam covariance index](https://github.com/eliottcassidy2000/math/commit/cd517e30633e0e320de6ee3e4d9cd637fe7516d7): separate what crosses a seam from the agreement information retained inside one side. In the bank these are the ordinary cut and the internal parity term.
- [Activated CRT compatible-overlap matching](https://github.com/eliottcassidy2000/math/commit/ab758f168fbcd1bc64eb41cc65ec7cf328b7819c): replace arithmetic probes by a graph with vertex capacities; in this case equality of the incidence budget produces complementary literal pairs, not a density theorem.

## Replay

The standalone JavaScript checks 6,282,243 unordered input pairs across widths 1–10 and distances 1–9, including the claimed bank size and unary counts.

```js
function build(r,T) {
  const bank=[];
  const one=i=>bank.push([[i,0]]);
  const edge=(i,j,bad)=>{for(let a=0;a<2;a++)bank.push([[i,a],[j,a^bad^1]])};
  if(r===1||T===1){for(let i=0;i<r;i++)for(let k=0;k<T;k++)one(i);return bank}
  if(r===2){for(let k=0;k<T-T%2;k++)edge(0,1,k%2);if(T%2){one(0);one(1)}return bank}
  if(T%2){
    if(r===3){edge(0,1,0);edge(0,1,1);edge(0,2,0);edge(1,2,0);one(2)}
    else {
      const m=r-r%2, es=[];
      if(m===4){for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)es.push([i,j,1])}
      else {
        const h=m/2;
        for(let i=0;i<h;i++){
          es.push([i,(i+1)%h,+(i===0)],[i+h,(i+1)%h+h,+(i===0)],[i,i+h,0]);
        }
      }
      if(r%2){const [i,j,b]=es.pop(); es.push([i,m,0],[m,j,b]);one(m)}
      for(const [i,j,b] of es)edge(i,j,b);
    }
    T-=3;
  }
  for(let k=0;k<T/2;k++)for(let i=0;i<r;i++)edge(i,(i+1)%r,+(i===0));
  return bank;
}
let checks=0;
for(let r=1;r<=10;r++)for(let T=1;T<=9;T++){
  const bank=build(r,T), N=1<<r;
  const expected=(r===1||T===1)?r*T:T%2?(r===2?2:r%2):0;
  if(bank.length!==r*T||bank.filter(q=>q.length===1).length!==expected)throw Error('size');
  const z=Array.from({length:N},(_,x)=>bank.map(q=>+q.every(([i,a])=>(x>>i&1)===a)));
  let min=Infinity;
  for(let x=0;x<N;x++)for(let y=0;y<x;y++){let d=0;for(let i=0;i<bank.length;i++)d+=z[x][i]^z[y][i];min=Math.min(d,min);checks++}
  if(min!==T)throw Error([r,T,min]);
}
console.log(checks);
```
