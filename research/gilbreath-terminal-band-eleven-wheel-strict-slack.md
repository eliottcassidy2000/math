# A strict four-prime-wheel improvement on actual terminal bands

Extend [the mod-15 terminal-band certificate](https://github.com/eliottcassidy2000/each-problem/blob/2e52a07e74ece44f67c7c436ca86e615ff5ed6de/gilbreath/mersenne-two-unit-terminal-band-fifteen-wheel.md). Consider **actual consecutive primes above 11** with L successive half-gaps g_j=1+Mt_j, M=2^k, t_j≥0. No assumption that all of them are small is used. The 3×5 wheel gives qΣt_j≥pL−range(h) using a shortest-path potential h. In the 3×5×7×11 wheel, a path cannot meet that inequality edge by edge for arbitrarily long: **in every phase of M**, the zero-slack graph for quotient cost is acyclic.

The maximum length of a completely tight stretch, uniform over the compatible 1155-phases, is
```
M mod 15      1     2      4     8
max tight    21    29    205    31
```
Thus if the corresponding maximum is Z, the exact strengthened inequality is
`q Σ_j t_j ≥ p L − range(h) + floor(L/(Z+1)).`
The denominator-weighted slack is integer. Partition the path into disjoint groups of Z+1 edges; each group has at least one positive unit of slack, and the potentials telescope. In the inherited heavy-gap count H=#{j:t_j≥2}, there is also a strict phase-specific gain: if k≡6 mod 12, the longest tight heavy-count stretch is 13, in **all five** refinements to modulus 1155. Thus in those phases
`8H ≥ L − 7 + floor(L/14).`
The other heavy-count phases admit tight cycles in this wheel and are not claimed to improve by this argument.

These are rigorous finite-state inequalities on the actual band because primes above 11 lie in the unit states. They strengthen the necessary span and heavy-gap density for the Mersenne two-unit lane when that band is present. They do not show that the necessary band cannot occur, do not give a uniform prime-gap upper bound, and do not prove Gilbreath. In particular a zero-slack walk in a smaller wheel is not itself a string of consecutive primes.

## Finite certificate and independent replay

For each residue M=2^k mod 1155 (period 60), for each unit state u and quotient c, pass to v=u+2(1+Mc) mod 1155 only if v is a unit. Under the quotient potential test, tightness requires c≤4 by the displayed potential data, so testing c<15 is enough. Under the heavy test, enumerating all 1155 quotient residues checks every cheapest indicator (the nonnegative representative minimizes it); any actual quotient tight at that edge must also be tight at the cheapest indicator. Build the directed zero-slack graph and use topological elimination with longest-path lengths. The maxima are proven by the absence of a directed cycle and the longest-path recurrence in this explicit finite graph.

```js
const W=1155, base=[1,2,4,7,8,11,13,14];
const P={
 1:[[7,8,[-10,-6,-13,-1,-12,0,-7,-3]],[1,6,[-1,-3,-4,0,-5,-1,-2,0]]],
 2:[[1,1,[-1,0,-1,-1,0,0,-1,0]],[1,8,[-4,-1,-7,-5,-2,0,-6,-3]]],
 4:[[1,1,[-2,0,-1,0,-3,-2,-3,-1]],[1,8,[-4,-1,-2,0,-7,-5,-6,-3]]],
 8:[[1,1,[-1,0,-1,-1,0,0,-1,0]],[1,6,[-3,-3,-4,-5,0,-1,-2,-2]]]
};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const states=Array.from({length:W},(_,i)=>i).filter(u=>gcd(u,W)===1);
const idx=new Map(states.map((u,i)=>[u,i]));
const maxima={1:0,2:0,4:0,8:0};
let M=1, period=0;
for(let k=0;!k||M!==1;k++,M=2*M%W){
 period++;
 for(let heavy=0;heavy<2;heavy++){
  const [p,q,h]=P[M%15][heavy], d=new Int32Array(states.length);
  const to=states.map(u=>{
   const list=[];
   for(let c=0;c<(heavy?W:15);c++){
    const v=(u+2*(1+M*c))%W, j=idx.get(v);
    if(j===undefined)continue;
    const slack=q*(heavy?Number(c>=2):c)-p-h[base.indexOf(v%15)]+h[base.indexOf(u%15)];
    if(slack<0)throw Error("bad inherited potential");
    if(slack===0){list.push(j);d[j]++;}
   }
   return list;
  });
  const queue=[], len=new Int32Array(d.length);
  for(let i=0;i<d.length;i++)if(!d[i])queue.push(i);
  for(let a=0;a<queue.length;a++){const i=queue[a];for(const j of to[i]){
   len[j]=Math.max(len[j],len[i]+1);
   if(--d[j]===0)queue.push(j);
  }}
  const z=queue.length===d.length?Math.max(...len):Infinity;
  if(!heavy)maxima[M%15]=Math.max(maxima[M%15],z);
  else if(z!==(k%12===6?13:Infinity))throw Error("heavy "+k);
 }
}
if(period!==60||JSON.stringify(maxima)!=='{"1":21,"2":29,"4":205,"8":31}')
 throw Error("certificate mismatch");
```

A possible next advance is to find an arithmetic upper bound on how often the required marked collar can pay these repeated slack edges. An improved lower toll alone remains a one-sided diagnostic.
