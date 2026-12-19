# The first false endpoint return in the Rule 30 seam graph

The [simple-cycle theorem and census through 46](https://github.com/eliottcassidy2000/math/blob/a61c303aba40dd9f60feb73e7d65e00ef22eb60e/research/hardy-rule30-unchanged-seam-functional-overlap-through-46.md) excludes new nonzero endpoint cycles after width 28. At width **47** a nonzero endpoint cycle finally reappears, with primitive period 3. It is **not** a new seam: it is the old word 011 continued well past its first zero wall. Widths 48–50 have only the zero loop. Thus the four genuine primitive words from the [original census](https://github.com/eliottcassidy2000/abstract-structures/blob/eaa8d7a8293a02095756b522c56ee98afca4b2ff/abstract-concepts/rule30-unchanged-seams-through-34-all-clocks.md) remain complete through 50, but the interior-wall condition now makes a real difference.

## Recurrence of false endpoints

Write the two-column state update as (a,b)→(b,R a XOR (a OR b)), with R the forward phase shift. It commutes with R. Suppose (0,z) first reaches (z,0) at width d (after d indexed steps). The next pair is (0,z XOR Rz). If z XOR Rz=Rʲz and z has primitive period p, each subsequent first-reset block is the previous block shifted by Rʲ. Its length is d+1 including the transition after the zero. Hence the raw endpoint test accepts the same z at exactly the widths
```
d + n(d+1)·p/gcd(p,j),   n=0,1,2,…
```
provided the initial block has no intervening zero. All n>0 are false positives for the first-wall test.

For z=011, d=11, Rz=110 and z XOR Rz=101=R²z. The three rotated blocks have length 12, giving the raw widths 11+36n and only the genuine width 11. In particular the width-47 counterexample to discarding the interior test cannot be removed just by requiring that the endpoint clock word be primitive: 011 already is. No width below 47 has a false nonzero endpoint in the combined exact censuses.

## Independent exact replay

This functional scan uses just two byte arrays; no adjacency list or queue is needed. Follow each zero-indegree deletion until it hits a node with another live predecessor or an undefined successor. Every later zero created is encountered immediately along that same chain. Every cycle survives; conversely after peeling, all positive-indegree nodes are cycle nodes because outdegree is at most one. Periodic clocks read closed walks in the overlap graph, so this test covers all finite clock periods at each width, not just those dividing 3.

```js
function endpointGraph(d) {
 const K=d>>1,N=1<<K,H=N>>>1;
 const out=new Uint8Array(N), deg=new Uint8Array(N);
 let edges=0;
 const pair=p=>{
  let a=0,b=p;
  for(let i=0;i<d;i++){const c=(a>>>1)^(a|b);a=b;b=c;}
  return (a&1)|((b&1)<<1);
 };
 for(let p=0;p<N;p++){
  const e=pair(p), bad=(e^p)&1;
  let h;
  if(!(d&1)){if(bad)continue;h=e>>>1;}
  else {h=bad;if((h?pair(p|N):e)&2)continue;}
  out[p]=h+1;deg[(p>>>1)+h*H]++;edges++;
 }
 for(let p=0;p<N;p++)if(!deg[p]){
  let u=p;
  while(out[u]){
   const v=(u>>>1)+(out[u]-1)*H;out[u]=0;
   if(--deg[v])break;u=v;
  }
 }
 const cycleStates=[];
 for(let p=0;p<N;p++)if(deg[p])cycleStates.push(p);
 return [edges,cycleStates];
}
for(const [d,e,states] of [
 [45,2089865,[0]], [46,4194289,[0]],
 [47,4201701,[0,3595117,5991862,7190235]],
 [48,8388557,[0]], [49,8385534,[0]], [50,16777207,[0]]
]){
 if(JSON.stringify(endpointGraph(d))!==JSON.stringify([e,states]))throw Error(d);
}
for(const z of [3,5,6]){
 let a=0,b=z, zero=[], end=[];
 for(let j=0;j<=83;j++){
  if(!b)zero.push(j+1);
  if(a===z&&!b)end.push(j);
  [a,b]=[b,((a>>>1)|((a&1)<<2))^(a|b)];
 }
 if(String(zero)!=="12,24,36,48,60,72,84"||String(end)!=="11,47,83")throw Error(z);
}
```

The [width-44 run](cauchy-rule30-seam-unchanged-through-spatial-44.md) used two-sided overlap pruning. The [antiperiodic entrance forest](https://github.com/eliottcassidy2000/abstract-structures/blob/86ddad7e2d9278c6538d031e945adf5018f5bde2/abstract-concepts/rule30-antiperiodic-entrance-forest.md) concerns a different transition, namely genuine period doubling at a wall. The [Collatz first-crossing/meeting dictionary](https://github.com/eliottcassidy2000/math/blob/618eaf657161e80f3b4eeec4f7993257aeffa228/05-knowledge/results/three_way_rotation_mixed_trace_collatz_receipts_chanpak_intervals_20261209.md) supplies the analogous warning: a later match is not a first-hit certificate. No implication for the physical single-impulse column is asserted.
