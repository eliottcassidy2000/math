# Exact adaptive one-error recovery from nonwrapping Gilbreath dyadic cells

The [fixed prism bank](https://github.com/eliottcassidy2000/math/blob/6bb71ab5f419f67f16418031c312e53f8f522fba/research/gilbreath-dyadic-comparison-prism-one-error.md) realizes the fixed optimum 3N/2 for N=2^m, m≥3. Switching from fixed to adaptive reads makes the exact budget **N+m** for all m≥1, even allowing repeated queries. This is the entire binary tape up to global complement, with no input syndrome or carry supplied. Use all nonwrapping dyadic cells, including comparisons whose index addition has a carry; no claim here about restricting the allowed positions to the hypercube subgraph.

For odd primes, set a_i=(p_i−1)/2 modulo 2. In the half-gap array, absolute difference modulo 2 is 1+S and the cell at depth 2^j−1 and position i is a_i XOR a_(i+2^j), when both endpoints lie in the block. The proof works for an arbitrary binary tape, not merely prime data.

## Two overlapping audits

For N≥4 put L=N/2 and c=L−1. Read the N−1 adjacent comparisons, naming an edge by its left endpoint. Audit the length-L interval of edge indices [0,L), and also [c,N−1). Each audit is one cell of displacement L, XORed with its reported adjacent comparisons. These intervals cover every adjacent edge and overlap in just c.

- Syndrome (0,0): the reported adjacent comparisons are all correct.
- Syndrome (1,1): the unique erroneous report is the shared adjacent comparison c.
- Exactly one nonzero syndrome: the possible mistakes are the failing audit itself and the L−1 adjacent comparisons in its interval exclusive of c. Put the failing audit candidate at slot c. The candidates fill a consecutive dyadic-length interval, with the dummy slot at an endpoint.

In the last case the error has already been spent. Choose the half of the current candidate interval not containing the dummy (or either half if the dummy was eliminated). Its aggregate is an allowed cell: the displacement is a power of two. The aggregate compared to the originally reported adjacent edges tells exactly whether the bad read lies in that half. Recurse. After log2 L=m−1 more reads the error is located, and integrating the corrected adjacent reports reconstructs the tape up to complement. The total is (N−1)+2+(m−1)=N+m. For N=2, read the one comparison three times.

## Sharp lower bound, including adaptive strategies

There are 2^(N−1) tapes modulo global complement. In a strategy of fixed height Q (pad early completions), for each tape the truthful transcript and the Q transcripts with a lie in exactly one specified position are all distinct: the first position where they differ determines the first lie along the corresponding play. Sets from distinct tapes must be disjoint if the decoder always succeeds. Thus 2^(N−1)(Q+1)≤2^Q. At Q=N+m−1 this fails, as Q+1=N+m>N=2^m. Therefore the concrete physical cells attain the information bound.

The construction is a vertex-tape dual of the noisy atom-mixing graph, where the variables live on edges with known boundary. Here the arithmetic object entering the graph is only the Rule-90 parity shadow. Exact recovery does not give frequencies of mismatches for real prime blocks, recover the missing integer heights, or prove Gilbreath. It gives a sharp statement about how and when to query the parity part that can be preserved.

The implementation below was replayed for every binary tape up to complement at N=4,8 and three deterministic tapes for each dyadic size through 1024 (every potential fault slot plus the truthful case, 7,856 runs).
```js
function decode(N,read){
  const L=N/2,c=L-1,a=[];
  for(let i=0;i<N-1;i++)a.push(read(i,i+1));
  const checks=[[0,L],[c,N-1]].map(([u,v])=>read(u,v)^a.slice(u,v).reduce((x,y)=>x^y,0));
  let bad=-1;
  if(checks[0]&&checks[1])bad=c;
  else if(checks[0]||checks[1]){
    const start=checks[0]?0:c;
    let u=start,v=start+L;
    while(v-u>1){
      const mid=(u+v)/2, takeRight=(c>=u&&c<mid);
      const [l,h]=takeRight?[mid,v]:[u,mid];
      const mismatch=read(l,h)^a.slice(l,h).reduce((x,y)=>x^y,0);
      if(mismatch===Number(takeRight))u=mid;else v=mid;
    }
    if(u!==c)bad=u;
  }
  if(bad>=0)a[bad]^=1;
  return a;
}
```
