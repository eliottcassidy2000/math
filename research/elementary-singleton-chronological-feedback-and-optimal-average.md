# Eight feedback reads still suffice in chronological order

For the 143 distinct complete elementary-rule diagrams from the public singleton seed, all equivalence classes are determined by tick four ([census and closure proof](https://github.com/eliottcassidy2000/math/blob/a2e895e68bb2e611fde6ff5d260f57e790608b68/research/elementary-rules-singleton-143-orbits-four-update-certificate.md)). The [eight-read feedback result](https://github.com/eliottcassidy2000/math/blob/e4a8e8fb6616c72312b473c3f6e2fc5dc7a1a7eb/research/gauss-elementary-singleton-orbits-minimum-cell-panels.md) allows selecting any coordinate from the completed panel. Here impose **nondecreasing read time**: at the current tick one may choose and read several cells before moving on, but a skipped earlier cell is no longer accessible.

The optimal worst case is still **8 reads**, meeting the information lower bound. The time-order restriction does have a cost if the 143 histories are sampled uniformly:

- Record first, then choose reads: optimum **1031/143** (113 depths of seven, 30 of eight), the unrestricted binary prefix-code optimum.
- Read chronologically: optimum **1035/143**, only four extra reads summed across all 143 histories. One optimal tree has four depths of six, 101 of seven and 38 of eight. Allowing more than eight reads on a rare branch does not improve this mean.

These are uniform over diagrams, not over the 256 tables, and time order does not mean only one cell may be read per tick.

## Exact certificate

At a state with a surviving set P and current tick t, discard constant observations and all observations before t. A nonconstant coordinate divides P into its zero and one subsets. Its contribution to the sum of depths is |P| plus both child costs, retaining its timestamp for the children. Each nonconstant query strictly reduces the set and can never be asked again on that branch. Thus 28 gives a cap that encompasses all undominated trees. The replay uses the balanced binary-prefix-code cost as a lower bound for pruning; every returned witness is then decoded against every distinct signature. The finite panel contains every position from −t through t and one representative vacuum site at each t. The 33-cell ring is used only to evaluate these local depth-four cones and does not change any relevant cell.

```js
const times=[];
const makeRule=r=>{
 let x=Array.from({length:33},(_,i)=>+(i===16)),v=[];
 for(let t=1;t<=4;t++){
  x=x.map((c,i)=>(r>>(4*x[(i+32)%33]+2*c+x[(i+1)%33]))&1);
  for(let j=-t;j<=t+1;j++)v.push(x[16+j]);
 }return v;
};
for(let t=1;t<=4;t++)for(let j=-t;j<=t+1;j++)times.push(t);
const n=times.length,V=[...new Map(Array.from({length:256},(_,r)=>{
 const x=makeRule(r);return [x.join(""),x];
})).values()];
if(n!==28||V.length!==143)throw Error("panel");
const Q=V.map((_,i)=>i);
function ideal(m){const k=Math.floor(Math.log2(m));return m*k+2*m-2**(k+1);}
function solve(chronological,depth){
 const memo=new Map();
 function go(P,d,t){
  if(P.length===1)return [0,P[0]];
  if(P.length>2**d)return [Infinity,null];
  const key=d+":"+t+":"+P.join(",");
  if(memo.has(key))return memo.get(key);
  const order=[];
  for(let j=0;j<n;j++){
   if(chronological&&times[j]<t)continue;
   const a=[],b=[];
   for(const i of P)(V[i][j]?b:a).push(i);
   if(a.length&&b.length&&Math.max(a.length,b.length)<=2**(d-1))order.push([j,a,b]);
  }
  order.sort((x,y)=>ideal(x[1].length)+ideal(x[2].length)-ideal(y[1].length)-ideal(y[2].length));
  let best=[Infinity,null];
  for(const [j,a,b] of order){
   if(P.length+ideal(a.length)+ideal(b.length)>=best[0])continue;
   const s=chronological?times[j]:0,[u,L]=go(a,d-1,s);
   if(u+P.length+ideal(b.length)>=best[0])continue;
   const [v,R]=go(b,d-1,s),cost=P.length+u+v;
   if(cost<best[0]){best=[cost,[j,L,R]];if(cost===ideal(P.length))break;}
  }
  memo.set(key,best);return best;
 }
 const [cost,T]=go(Q,depth,0);if(!T)throw Error("no tree");
 const hist={};let total=0;
 for(const i of Q){
  let node=T,d=0,last=0;
  while(typeof node!=="number"){const j=node[0];if(chronological&&times[j]<last)throw Error("time");
   last=times[j];node=node[1+V[i][j]];d++;
  }
  if(node!==i)throw Error("leaf");
  hist[d]=(hist[d]??0)+1;total+=d;
 }
 if(total!==cost)throw Error("decoded total");
 return {cost,hist};
}
const a=solve(true,8),b=solve(true,28),c=solve(false,8);
if(a.cost!==1035||b.cost!==1035||c.cost!==1031
 ||JSON.stringify(a.hist)!=='{"6":4,"7":101,"8":38}'
 ||JSON.stringify(c.hist)!=='{"7":113,"8":30}')throw Error(JSON.stringify({a,b,c}));
```

This is a read-budget theorem for public fixed-seed cellular-automaton diagrams. It does not give a rule for the infinite center trace of Rule 30.
