# Twelve adaptive carries without repeating a logical query

The [known-owner six-bit Latin model](https://github.com/eliottcassidy2000/math/blob/ef09a0ffb3e291084b4043466acac3a13ee8f489/research/moore57-six-bit-latin-adaptive-one-fault-eleven-to-twelve.md) needs twelve adaptive carries to correct one wrong answer. The same depth is attainable with **22 prepared positions**, one per logical query, and **no repeated logical query on any branch**. The inventory minimum at depth twelve is between 18 and 22: the distance-three lower bound for the entire prepared bank applies even under adaptivity.

Write the three families as (x,u), (y,v), (w,z). Prepare all four joint patterns on each of (x,y), (u,w), (v,z). For each of (u,y),(v,x),(w,x),(z,x), prepare the two queries whose first coordinate is 1. Finally add (x=0,w=0) and (y=0,u=0).

Read the four (x,y) patterns. If exactly one says yes, the first stage is truthful. Read u using y and the other three using x. Verify the reported patterns of (u,w) and (v,z). If a verification fails, the fault could be the verification itself or either individual read. It is now spent. Test the two single-flip patterns of that pair, stopping on yes. Both are fresh; two negative answers show that only the check failed. The cost is at most 4+4+2+2=12.

If the first stage instead has zero or two yes answers, the fault is already spent. Learn (u,w) in at most three truthful pattern queries. Query x=0 gated by w, and y=0 gated by u (the only additional prepared queries are the zero gates). Use the true x to read v,z. This costs at most 11 and does not revisit the initial (x,y) patterns.

The following replay uses 0=x, 1=y, 2=u, 3=v, 4=w, 5=z. It checks all 832 assignment and possible fault-time settings, including fault times after termination.

```js
const pairs=[[0,1],[2,4],[3,5]], solo=[[2,1],[3,0],[4,0],[5,0]];
function run(t,f){
 let k=0;const seen=new Set();
 function ask(i,a,j,b){const key=i<j?[i,a,j,b].join():[j,b,i,a].join();if(seen.has(key))throw Error('repeat');seen.add(key);return Number((t>>i&1)===a&&(t>>j&1)===b)^Number(++k===f);}
 const readPair=(i,j,all)=>{let value=[],next;for(let p=0;p<(all?4:3);p++){if(ask(i,p>>1,j,p&1)){value.push(p);if(!all)break}}return all?value:value[0]??3;};
 const v=Array(6);const g=readPair(0,1,true);
 const get=(i,j)=>ask(i,1,j,v[j]);
 if(g.length===1){
  [v[0],v[1]]=[g[0]>>1,g[0]&1];
  for(const [i,j] of solo)v[i]=get(i,j);
  for(const [i,j] of pairs.slice(1))if(!ask(i,v[i],j,v[j])){
   if(ask(i,v[i]^1,j,v[j]))v[i]^=1;
   else if(ask(i,v[i],j,v[j]^1))v[j]^=1;
  }
 }else{
  const p=readPair(2,4,false);[v[2],v[4]]=[p>>1,p&1];
  v[0]=ask(0,0,4,v[4])^1;v[1]=ask(1,0,2,v[2])^1;
  v[3]=get(3,0);v[5]=get(5,0);
 }
 if(v.some((x,i)=>x!==(t>>i&1))||k>12)throw Error([t,f,k,v]);
 return [k,[...seen]];
}
let max=0, bank=new Set();
for(let t=0;t<64;t++)for(let f=0;f<=12;f++){const [k,W]=run(t,f);max=Math.max(max,k);for(const x of W)bank.add(x);}
if(max!==12||bank.size!==22)throw Error([max,bank.size]);

```

The lower inventory bound follows because two words within distance two in the whole prepared inventory share a possible transcript with at most one wrong answer each. Thus the published singleton averaging argument for a fixed bank still applies. This is a local chart decoder, not a graph-edit claim or a Moore-57 construction.
