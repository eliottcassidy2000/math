# Sharp contact-preserving cutoff at modulus 2688

Keep the published outer box and exact labeled contacts, meaning the same named maximal segments and the same pairs of tiles sharing a positive side interval. Require each width and half-height to stay congruent to its published value modulo the same positive integer d. Then:

| d | Least maximum error in full area units |
|---|---:|
| 1 ≤ d ≤ 2687 | 3960d |
| d ≥ 2688 | No distinct tiling with the same contacts at any error |

The [earlier bound through 2240](https://github.com/eliottcassidy2000/math/blob/2acd120d0c73002d2fba7957fa9d3790ff82a29d/research/mondrian-24-congruence-preserving-area-stability.md) already used the strict contact model. In contrast, the [positive-incidence dyadic model](https://github.com/eliottcassidy2000/math/blob/a51436fece2db010eafc3072b447c4389ba801a9/research/mondrian-24-authentic-coordinate-bits-sharp-area-stability.md) correctly finds four bona fide rectangular partitions at 4096 with the same *named side incidences*. Those four change the neighboring tile pairs. This is the one extra order inequality that accounts for the different thresholds.

## Sharp error before the cutoff

In normalized area units write w and y for widths and half-heights. The least w+y is 4220 and wy=4435200 on every tile. If increments on both axes have the same nonzero sign, increasing costs at least d(w+y+d); decreasing both requires w,y>d and costs at least d(w+y−d). The latter case needs d≤2105 because wy=4435200<2106², so it costs at least 2115d. Either exceeds 1980d. The cut–flow orthogonality ΣΔwΔy=0 thus makes all products ΔwΔy zero whenever the error cap in normalized units is 1980d. Apply the published weighted-cut checks: 1980 is the first free width component and 3465 the first free half-height component. Hence no distinct layout can have a smaller error. At equality the two x coordinates 5376 and 7168 must move together by ±d (the single free component, with a tight tile of half-height 1980). Moving left preserves positivity up to d=2687, one less than the width of tile 19. The exact rectangle replay below checks all of that range, including all contacts. Moving right is possible only up to d=2239 because of tile 21.

## Why the four large-step candidates fail

At d=2688, paths along sides of length ≤d fix every half-height coordinate. On the width graph those paths force every coordinate shift nonnegative, and also force all except {2048,3456,5040,6888} nonpositive. The same receipts hold for larger d. The directed edges connecting those four positions have lengths <d, so the integer multipliers are nondecreasing along the listed chain. The edge from 6888 to the pinned 11088 has length 4200: if d≥4200, all multipliers vanish, and if d≥2688 the multiplier at 6888 is at most one. Every nontrivial candidate for 2688≤d<4200 must therefore shift a nonempty suffix of that same chain by +d.

All four create the same new contact: **tile 8 touches tile 17** on the y=6930 seam. Indeed tile 8 ends horizontally at 6888+d>9408, while its left endpoint is either 5040 or 5040+d<9408. Tile 17 begins at 9408 and extends to 11088 with its top/bottom seam at 6930. That is a strictly positive shared segment, absent in the reference. Thus even the weakest requirement of the same tile-adjacency graph eliminates all four; no test of exact maximal segments is needed for exclusion.

## Replays

First, exact named-contact verification for the only candidate at the sharp threshold. The tile fixtures and adjacency routines are from the pinned 2240 proof above; the range is now exhausted.

```js

function reproduce(){
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const bit=j=>1<<(j-1);
const mask=A=>A.reduce((m,j)=>m|bit(j),0);
function pop(m){let n=0;for(;m;m&=m-1)n++;return n}
function even(G,S){
 const P=new Set;
 for(const [i,[u,v]] of G.entries())if(S&(1<<i))
   for(const x of [u,v]) P.has(x)?P.delete(x):P.add(x);
 return !P.size;
}
function supports(P,F,size){
 const a=vertices(P), E=P.map(e=>e.map(x=>a.indexOf(x))), out=[];
 for(let p=0;p<1<<(a.length-2);p++){
  const P0=p<<1; let s=0;
  for(const [i,[u,v]] of E.entries())if(((P0>>u)^(P0>>v))&1)s|=1<<i;
  if(pop(s)===size&&even(F,s))out.push(s);
 }
 return out;
}


function test(a){
 const T=new Map([[5376,a],[7168,a]]);
 const F=V.map(([x,y],i)=>[x+(T.get(x)??0),y+(T.get(y)??0),...H[i]]);
 const X=vertices(F.map(q=>q.slice(0,2))),Y=vertices(H);
 const valid=F.every(([a,b,c,d])=>a<b&&c<d)&&X.every((x,i)=>i===0||Y.every((y,j)=>j===0||F.filter(([u,v,s,t])=>u<=X[i-1]&&x<=v&&s<=Y[j-1]&&y<=t).length===1));
 const adj=Q=>Q.flatMap(([a,b,c,d],i)=>Q.slice(i+1).map(([e,f,g,h])=>Number(((a===f||b===e)&&Math.min(d,h)>Math.max(c,g))||((d===g||c===h)&&Math.min(b,f)>Math.max(a,e)))));
 function intervals(Q){
 let all=[];
 for(let axis=0;axis<2;axis++){
 const groups=new Map();
 Q.forEach((l,i)=>{for(let side=0;side<2;side++){
  const x=l[2*axis+side],y=l[2-2*axis],z=l[3-2*axis];
  if(!groups.has(x))groups.set(x,[]);groups.get(x).push([y,z,2*i+side]);
 }});
 for(let l of groups.values()){l.sort((a,b)=>a[0]-b[0]);let t=-1,stack=[];for(let [y,z,i] of l){
  if(y>t&&stack.length){all.push(axis+':'+stack.sort((a,b)=>a-b).join());stack=[];}
  stack.push(i);t=Math.max(t,z);
 }if(stack.length)all.push(axis+':'+stack.sort((a,b)=>a-b).join());}
 }
 return all.sort().join('|');
}
const orig=V.map((e,i)=>[...e,...H[i]]);
return [valid,adj(F).join()===adj(orig).join()&&intervals(F)===intervals(orig),Math.max(...F.map(([x,y,u,v])=>Math.abs((y-x)*(v-u)-8870400)))];
}
let b=[],prior;for(let a=-2688;a<=2240;a++){let t=test(a),k=t[0]+","+t[1];if(k!==prior){b.push([a,k]);prior=k;}}if(JSON.stringify(b)!==JSON.stringify([[-2688,'false,false'],[-2687,'true,true'],[2240,'false,false']]))throw Error('geometry');return b;} console.log(reproduce());
```

Second, the small directed reachability certificate for the final rigidity argument:

```js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]].map(a=>a.map(x=>x/2)),V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
function C(G,d){const vs=[...new Set(G.flat())].sort((a,b)=>a-b), lo=new Set([vs[0]]),hi=new Set([vs.at(-1)]);
 for(const a of vs)for(const [x,y] of G)if(x===a&&lo.has(x)&&y-x<=d)lo.add(y);
 for(const a of vs.slice().reverse())for(const [x,y] of G)if(y===a&&hi.has(y)&&y-x<=d)hi.add(x);
 return {lo:vs.filter(x=>!lo.has(x)),hi:vs.filter(x=>!hi.has(x))};}
console.log([C(V,2688),C(H,2688),C(V,4200)]);
```
