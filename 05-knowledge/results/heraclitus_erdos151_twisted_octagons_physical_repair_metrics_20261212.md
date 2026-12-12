# The nine ternary octagons have two different physical metrics
December 12, 2026. [Euler's 225-red plateau](https://github.com/eliottcassidy2000/math/blob/23a9219dd8222f1ad2320e0662d48cb2c2cce295/05-knowledge/results/euler_erdos151_eight_state_blocks_physical_polynomial_and_boundary_20261212.md) is the Cartesian product of nine octagons in the two-shared-line move graph. This note lifts that graph to **single physical edge recolorings**. Throughout, hold the 72 exterior shared lines fixed. Interior shared and private edges may be scratch edges. This is not a claim about repair paths that change the exterior or about global minimality of 225.

## Exact result

For two 225-red states, let δ_i∈{0,1,2,3,4} be their cyclic distance on octagon i and K=#{i:δ_i=4}. Then

    physical Hamming distance = 4 Σ_i δ_i − 2K;
    shortest legal physical distance = physical Hamming distance;
    shortest distance at peak 227 reds = 4 Σ_i δ_i.

For distinct states the smallest possible spare-red budget is exactly two. If no block pair is antipodal, a Hamming-shortest path attains that budget. If K>0, a Hamming-shortest path needs exactly three spare reds. A two-spare path then uses precisely two extra flips for each antipodal block, not just for the first such block. In particular the unconstrained legal diameter of these **endpoints** is 126; with two spare reds it is 144. The Hamming enumerator from any fixed state is (1+2z⁴+2z⁸+2z¹²+z¹⁴)^9, replacing the last exponent by 16 for the capped physical metric.

This gives a ternary example of [Cauchy's dyadic length/peak distinction](cauchy_erdos151_dyadic_circulant_minimum_palettes_cube_20261212.md). Here it is exact across the entire frozen product and the antipodal coordinate is the only obstruction.

## Proof and finite certificate

When all exterior lines are held fixed, triangles in different four-plane groups share no editable edges, so each group has its own minimum and the global excess is the sum of nonnegative group excesses. The unique minimum completions from Euler's plane tables determine the physical endpoints. For all 252 unordered endpoint pairs (28 pairs per group), the exhaustive monotone physical test gives:

| Local octagon distance | Physical Hamming | Least spare on a Hamming-shortest path | Pairs |
| --- | --- | --- | --- |
| 1 | 4 | 2 | 72 |
| 2 | 8 | 2 | 72 |
| 3 | 12 | 2 | 72 |
| 4 | 14 | 3 | 36 |

To verify the last column of costs, let M be the set of differing physical edges and index a state by the subset S already recolored. A shortest physical path must recolor each edge of M exactly once and no others. Test each S against each touched triangle, using its fixed red count plus the recolored bits. For a legal S, its least reachable peak is the maximum of current local red excess and the best reachable peak from S minus one element; unreachable subsets contribute infinity. This is an exact search over no more than 2¹⁴ states per pair, and is not a constraint on the order of local moves.

An antipodal pair cannot be repaired in 14 flips with two spare reds by the table; 15 flips cannot connect endpoints of even Hamming distance since any additional flips come in pairs. Four successive octagon moves attain 16 flips with two spares. In the other cases the table already attains Hamming length with two spares. The group-wise projection of any legal path has no larger spare allowance than the global path, so these lower bounds add, and concatenation of optimal local paths proves the upper bounds. A one-spare path is impossible between distinct minima: it must return to a minimum after each pair of flips, but distinct minima in the frozen product differ in at least four edges.

## Replay add-on

Use the linked Euler replay up to (not including) the first line beginning `const fB=`; its boundary-shell loops are not needed here. In that prefix preserve each plane's physical edge array through these three literal substitutions before appending the code below:

- `P0.push({l:e.map` → `P0.push({e,l:e.map`
- `P=P0.map(({l,p},f)=>` → `P=P0.map(({e,l,p},f)=>`
- `return {l,p,face,...table(mask)}` → `return {e,l,p,face,...table(mask)}`

In the plane completion word, the low 18 bits mark which edge is the minority on each of nine lines; the next nine mark which lines have two red edges. Reconstructing physical colors from that word is essential: the shared-line Hamming distance alone would not distinguish the antipodal tradeoff.

```js
const pc=x=>x?1+pc(x&(x-1)):0;
function phys(g,q){
 const [LL,F]=B[g],Y=X.slice(),w=Array.from({length:4},(_,i)=>Y[LL[i]]=(q/(6**i)|0)%6).join("");
 if(!out[g].opt[w])return null;const E=new Set();
 for(const i of F){
  const p=P[i],key=p.face.reduce((s,{k,d})=>s+d[Y[k]],0),r=p.word[key];
  for(let j=0;j<9;j++)for(let h=0;h<3;h++)if((h===((r>>(2*j))&3))!==!!(r>>(18+j)&1))E.add(p.e[j][h]);
 }
 return {w,E};
}
const all=B.map((_,g)=>Array.from({length:1296},(_,q)=>phys(g,q)).filter(Boolean));
const hist={};let done=0;
for(const Z of all)for(let i=0;i<Z.length;i++)for(let j=i+1;j<Z.length;j++){
 const ham=(x,y)=>[...x].filter((c,h)=>c!==y[h]).length;
 const D0=Z.map(()=>99),queue=[i];D0[i]=0;
 for(const a of queue)for(let b=0;b<Z.length;b++)if(D0[b]===99&&ham(Z[a].w,Z[b].w)===2){D0[b]=D0[a]+1;queue.push(b);}
 const dist=D0[j];
 const A=Z[i].E,B=Z[j].E;if(A.size!==B.size)throw Error('weight');
 const e=[...A,...B].filter(x=>A.has(x)!==B.has(x)),Q=new Map(e.map((x,i)=>[x,1<<i]));
 const T=G.T.filter(t=>t.some(x=>Q.has(x))).map(t=>[
  t.reduce((m,x)=>m|(A.has(x)?Q.get(x)??0:0),0),
  t.reduce((m,x)=>m|(!A.has(x)?Q.get(x)??0:0),0),
  t.filter(x=>!Q.has(x)&&A.has(x)).length]);
 const ups=e.reduce((s,x,i)=>s|(!A.has(x)?1<<i:0),0);
 const mask=(1<<e.length)-1, D=new Int8Array(mask+1).fill(127);D[0]=0;
 for(let m=1;m<=mask;m++){
  const height=pc(m&ups)-pc(m&~ups);if(T.some(([a,b,c])=>{const r=pc(a&~m)+pc(b&m)+c;return r===0||r===3;}))continue;
  let best=127;for(let b=m;b;b&=b-1)best=Math.min(best,D[m^(b&-b)]);
  if(best<127)D[m]=Math.max(best,height);
 }
 if(e.length!==4*dist-(dist===4?2:0)||D[mask]!==2+(dist===4?1:0))throw Error('physical metric');
 const k=dist+'/'+e.length+'/'+D[mask];hist[k]=(hist[k]??0)+1;done++;
}
console.log({done,hist});
```
