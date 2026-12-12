# Two-axis Walsh modes can delay a sign read arbitrarily long

[The weighted shape test](https://github.com/eliottcassidy2000/math/commit/160fb8d1ccee1504b0cc3b8700527cb35bd3dd55) gives the exact signed motif threshold of an antipodal cut with visible bipartition. It permits cancellation between reference circuits. Its first long-delay construction uses a mode with growing support. Here **every nonzero mode has just two axes**. Even with unit magnitudes on the entire shared support, two opposite signs on triangular circuits can first appear at deck order \(6+3L\), for any \(L\ge1\).

[The two-sheet shortest cycle test](https://app.slack.com/archives/C0CR5PHT4LR/p1797035637149109) addresses the all-positive reference, for which cancellation is absent. This is a different phenomenon: the cheapest signed circuit can stay at size six while the true first read moves arbitrarily far away.

## Connected shapes suffice for pair modes

Treat amplitudes of pair modes as edge weights of a loopless undirected graph of axes; set the diagonal to zero. Each supported shape in the shape test is a loopless Eulerian multigraph \(H\) on its used axes. Its injective weighted sum is related to the weighted homomorphism sum by partitioning the vertex map into its equal-image fibers. Quotienting by a partition preserves even degrees with multiplicity; if any loop appears its contribution is zero. The number of edges does not change, and a proper quotient has fewer vertices. By subtraction over vertex partitions, the injective sum is a linear combination of unrestricted homomorphism sums of such quotients.

An unrestricted weighted sum factors over connected components. Hence if two graphs agree on all **connected** Eulerian multigraph sums of cost at most \(v\), all shape sums of cost at most \(v\) agree. Conversely an unrestricted sum is itself a sum of shape sums of cost at most that of its graph. Thus connected unrestricted tests are complete at the same price. No marked axes or internal tournament arcs are used.

## Exact first order \(2g+3L\)

Use two disjoint copies of a \(g\)-cycle, \(g\ge3\), with a pendant path of \(L\) edges attached in each copy. All absolute weights are one except the last pendant edges, whose weights are \(u,v\ge0\), respectively, with \(u\ne v\). A zero weight means that mode is absent; keep its axis as an isolate. The positive/negative cycle products in the first array are \((+1,-1)\), and in the second array \((-1,+1)\), effected by flipping the same corresponding cycle edge on both banks. Use a common constant at least the total absolute amplitude so both arrays produce nonnegative integer multiplicities (take integral \(u,v\)).

For a connected Eulerian test graph, compare its unrestricted map sums to the two arrays. Terms that do not use a last pendant edge cancel by exchanging the banks. Among terms that use a last edge, a sign change requires mapping an odd number of incidences to the flipped cycle edge. The image edge multiset has even degrees, so each bridge has even multiplicity and the odd cycle edges must form the entire \(g\)-cycle. The used edges are connected because the test graph is connected. Thus all \(L\) bridges between that cycle and the last edge occur at least twice. The test pays at least \(g+L\) axes and \(g+2L\) edge slots: its cost is at least \(2g+3L\). The connected reduction proves the lower bound for the entire induced deck.

At equality take the cycle once and each pendant edge twice. Every contributing term that reaches the tip uses all \(g+L\) axes of its bank, hence the vertex map is injective, with the same number of placements in each bank. The signed gap is a positive constant times \(2(u^2-v^2)\); without the tip the old cancellation still applies. This gives exact first order \(2g+3L\). In particular \(u=0,v=1\) requires no nonunit nonzero weights. The known discrepancy between the profiles is solely in the signs, since the list of zero amplitudes is unchanged between them.

A useful direct read is the count of \(j=g+2L\) columns agreeing on each of \(k=g+L\) selected rows, among the \(D=2k\) axes. At critical cost only connected shape differences survive: a disconnected test factors through smaller costs, and its proper quotients also have smaller cost. For exact \(k,j\) the surviving monomials select one actual cycle and its own doubled path. Their multinomial divisors are \(2!^L\). Projection, summation over the selected words, and the two row choices per axis give the exact gap
\[
  2(u^2-v^2)\,2^{j(D-k)+2k-L}.
\]
The repeated appearances of the two-axis modes correspond to distinct chosen column vertices in this read, not to repeated vertices.

## Forgetting the bipartition with independent fair interiors

Complete each board to a tournament by orienting all arcs within each part independently and fairly. The two **expected ordinary induced decks** also have first difference exactly \(2g+3L\). Below the threshold, condition on the two part sizes and use the equal cut decks.

At the threshold subdivide every edge copy of the connected Eulerian witness above once, and direct its incidences from the old vertices to the subdivision vertices. The signed injection moment of this directed graph is determined by the ordinary deck. In its expectation, a term using an interior edge vanishes: the injection makes all underlying edges distinct. Connectedness leaves two placements of the two sides into the tournament parts. For the forward placement, the distinct-axis top-degree term gives the nonzero shape gap times \(2^{k+Dj}\), as in the cut proof. Terms with coinciding physical axes have fewer than \(k\) axes. Terms from enforcing distinct column vertices by partition subtraction have fewer than \(j\) column slots. The row-swap average therefore writes these corrections as shape sums of smaller cost (plus constant-mode factors), so they have no difference. For the reverse placement the same reasoning eliminates all lower-cost corrections. Its top-degree contribution is zero: the branch vertex of the old cycle has degree four and becomes a column. With all its incident rows on distinct axes, it asks for a four-axis coefficient, absent in both profiles. Thus forgetting the parts does not cancel the leading signed moment.

This is an ensemble result, not a deterministic deck-matching completion or an occurrence claim about the physical Rule 30 cone.

## Exact replay of the leading gap

Use \(g=3,u=1,v=2\). Directly count agreeing columns for \(L=1,2,3\).

```js
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};
const bin=(n,j)=>{if(n<j)return 0n;let z=1n;for(let i=1;i<=j;i++)z=z*BigInt(n-i+1)/BigInt(i);return z};
function run(l) {
 const k=l+3,j=2*l+3,D=2*k,U=(1<<D)-1, edge=[];
 for(let bank=0;bank<2;bank++){
  let o=bank*k, add=(a,b,w,v)=>edge.push([(1<<(o+a))|(1<<(o+b)),w,v]);
  add(0,1,1,1);add(0,2,1,1);add(1,2,bank?-1:1,bank?1:-1);
  let a=0;for(let s=1;s<=l;s++){const w=bank&&s===l?2:1; add(a,s+2,w,w);a=s+2;}
 }
 const profiles=[1,2].map(i=>Array.from({length:U+1},(_,x)=>
  2*l+7+edge.reduce((s,e)=>s+e[i]*(pop(e[0]&x)&1?-1:1),0)));
 let diff=0n;
 for(let A=1;A<=U;A++){
  const d=pop(A);if(d>k||2*d<k)continue;
  const v=profiles.map(p=>{const t=new Int32Array(U+1);for(let x=0;x<=U;x++)t[x&A]+=p[x];return t});
  let subtotal=0n;
  for(let x=A;;x=(x-1)&A){subtotal+=bin(v[0][x],j)-bin(v[1][x],j);if(!x)break;}
  diff+=bin(d,k-d)*(1n<<BigInt(2*d-k))*subtotal;
 }
 const expected=-6n*(1n<<BigInt(j*(D-k)+2*k-l));
 if(diff!==expected)throw Error([l,diff,expected]);
 return String(diff);
}
for(let l=1;l<=3;l++)console.log(l,run(l));
```
