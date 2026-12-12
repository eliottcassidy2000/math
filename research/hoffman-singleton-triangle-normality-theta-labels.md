# No Hoffman–Singleton triangle holes on triangle-free theta label charts

A theta graph consists of three internally disjoint paths between two vertices. **Result:** if each retained-label compatibility component is a pseudoforest, a barbell with trees attached, or a triangle-free theta with trees attached, then every integer target in the nonnegative rational switch-triangle cone has an integer filling. Here a label is a physical edge, and compatibility means two labels occur together in some saturated matching. This extends the [barbell criterion](https://github.com/eliottcassidy2000/math/commit/28bf625229e497bb89eb5c199d948b9e512b9590) to components with three competing paths, not just to two cycles connected by a bridge.

## Why only a few flow columns matter

In a triangle-free retained-label component a switch state cannot support three labels: those three would be pairwise compatible. Thus its switch subgraph has maximum degree two. Leaf removal gives integer path flows. Each switch cycle has one remaining parameter with integer lower and upper bounds. Its effect on label totals is its alternating label-count vector.

Project a switch cycle to a nonbacktracking closed label walk in the theta. It cannot enter an attached tree, and it walks each chosen path completely. Between the two junctions directions alternate, so its path word has even length. Each path can appear at most twice, as the pair of labels on any transition occurs together in at most one state in each switch parity. There are therefore only words of length two, four or six in the three path names, with distinct cyclic neighbors and at most two occurrences of each name. Discard words of odd total physical length.

Fix one end as A. Give each path two slots, the parity of the state at its transition nearest A. If the parity at the current junction is $u$, then choosing a forward path uses slot $u$ and a reverse path of length $\ell$ uses $u+\ell-1\bmod2$. Update parity by adding $\ell$. No cycle can reuse a slot, and different switch-cycle components cannot share one. Retaining only this nearest-A transition can admit extra artificial cases but cannot exclude an actual cycle.

Each circulation column has only five representative coordinates: the two junction labels and the first interior label on each path (omit it for a length-one path). Other interior coordinates repeat that path's first value up to the fixed alternating signs. Junction coordinates are sums of the signs at departures in the path word. The first interior coordinate gets the departure sign times $-1$ forward, or times $(-1)^{\ell-1}$ in reverse. Thus only parity and the presence of an interior coordinate enter. Without a length-one path there are four unordered parity triples; with one, triangle-freeness forces the other lengths at least three and there are three parity pairs. These are the seven cases in the replay.

## Why the modular check proves nonnegative integrality

For each representative case enumerate the allowable columns and every group with disjoint slot masks. For every linearly independent group, the gcd of the full-column minors is **one**. This means the column group generates all integer points in its real span; dependent groups need no additional condition because their independent subgroups were tested too. The seven small cases contain 94 groups in total.

To use the test, subtract any integer particular solution to the state margins on each cycle before imposing the label margins. The remaining equations have integer right-hand side in the alternating columns, and intersect a product of closed intervals with integer endpoints. If the intersection is nonempty, take a vertex. Its variables at interval endpoints are integers. The others' columns must be independent, since a dependence would give a small feasible displacement in both directions. Saturation of their column group forces the remaining coefficients to be integers. This yields a nonnegative integer filling, not just an unrestricted signed solution.

The cooccurrence and nonbacktracking inputs are the same as in [the pseudoforest theorem](https://github.com/eliottcassidy2000/math/commit/d817c5e61c4640a846d96711f0f6852f83193862). The five-coordinate projection is inspired by [the small-mass three-path calculation](https://github.com/eliottcassidy2000/math/commit/a1087500e76379ff29e09e5fdb47a5faa7d7673f), but this theorem restricts the **label compatibility graph**, not the state count or total mass. The [positive hole repair](https://github.com/eliottcassidy2000/math/commit/378872929cbfea4c87317d28878211222b9c95f0) is a reminder that the actual cone and the signed lattice are different tests. No claim is made for theta components containing triangles, or for higher cycle rank.

## Exact replay

```js
function replay(){
function vec(seq,ls,s0){
 let w=0;const v=[0,0,0,0,0];
 for(let i=0;i<seq.length;i++){
  const x=seq[i],l=ls[x],s=s0*(-1)**w,fw=i%2===0;
  v[i%2]+=s;
  if(l>1)v[2+x]+=s*(-1)**(fw?1:l-1);
  w+=l;
 }
 return v;
}
function columns(ls){
 const m=new Map;
 for(let k of [2,4,6]){
  function dfs(a){
   if(a.length!==k){for(let j=0;j<3;j++)if(a.at(-1)!==j&&a.filter(x=>x===j).length<2)dfs(a.concat(j));return;}
   if(a[0]===a.at(-1)||a.reduce((s,x)=>s+ls[x],0)%2)return;
   for(let phase=0;phase<2;phase++){
    let w=phase,mask=0;
    for(let i=0;i<k;i++){let x=a[i],l=ls[x],e=1<<(2*x+((w+(i%2?l-1:0))%2));if(mask&e){mask=-1;break;}mask|=e;w+=l;}
    if(mask<0)continue;
    const v=vec(a,ls,phase?-1:1);
    const first=v.find(Boolean);if(first<0)for(let i=0;i<v.length;i++)v[i]=-v[i];
    m.set(mask+":"+v,[mask,v,a]);
   }
  }
  dfs([]);
 }
 return [...m.values()];
}
function det(M){if(!M.length)return 1;return M[0].reduce((s,x,i)=>s+(-1)**i*x*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function test(ls){
 const c=columns(ls), anomalies=[];let tries=0;
 function walk(o,mask,j){
  if(o.length){
   let g=0;
   for(let r=0;r<32;r++)if(r.toString(2).replaceAll("0","").length===o.length){
    const M=[];for(let i=0;i<5;i++)if(r>>i&1)M.push(o.map(x=>x[1][i]));
    g=gcd(g,det(M));
   }
   if(g>1)anomalies.push([g,o]);tries++;
  }
  for(let i=j;i<c.length;i++)if(!(mask&c[i][0]))walk(o.concat([c[i]]),mask|c[i][0],i+1);
 }
 walk([],0,0);return [ls,c.length,tries,anomalies];
}
const out=[[2,2,2],[2,2,3],[2,3,3],[3,3,3],[1,3,3],[1,3,4],[1,4,4]].map(test);
if(out.some(x=>x[3].length)||out.reduce((n,x)=>n+x[2],0)!==94)throw Error('saturation');
return out.map(x=>x.slice(0,3));
}
console.log(replay());
```
