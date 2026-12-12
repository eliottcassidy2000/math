# The least same-face clearance of the symmetric Hoffman–Singleton triangle hole

For [Gauss's symmetric 25-unit hole](https://github.com/eliottcassidy2000/math/blob/378872929cbfea4c87317d28878211222b9c95f0/05-knowledge/results/gauss_hoffman_singleton_positive_triangle_hole_and_one_layer_repair_20261212.md), permit additional demand on the 75 already marked rows, remaining on the original face. The minimum additional mass **per chart** is **four for every odd dilation**, zero for even dilations. There are 915 optimal fillings at each odd dilation. If the repair must preserve the marked order-five rotation, the odd clearance is **five**, attained by exactly two fillings.

These are statements about *demand increments*, not about adding a nonnegative triangle packet. In fact no fillable packet supported on the original face can repair the odd hole, even if its mass is arbitrarily large: subtracting the two integral fillings would give a signed integral filling on that face, contrary to its \(\mathbb Z/2\) obstruction. The distinction is independent of ambient signed saturation.

## General law for a cubic, three-edge-colored face

The 50 face triangles are vertices of a connected nonbipartite cubic graph \(G\). Every active row joins the two face triangles at that row; edges are colored by the three row charts. Each color is a perfect matching. The graph is simple, since two switch triangles cannot share a pair of chart vertices. In a filling with triangle weights \(x_v\in\mathbb Z_{\ge0}\), the demand at an edge \(uv\) is \(x_u+x_v\), and every chart has total mass \(\sum_v x_v\).

At odd level \(m=2s+1\) put \(b_v=x_v-s\). The constraints are \(b_u+b_v\ge1\). Therefore \(I=\{v:b_v\le0\}\) is independent, with complement \(C=\{v:b_v\ge1\}\) a vertex cover. Every edge inside \(C\) carries at least one unit of excess over \(m\). For \(N\) vertices, counting the incidences of \(I\) in the cubic graph gives
\[
\sum_{uv\in E(G)}(b_u+b_v-1)\ \ge\ |E(G[C])|
=3(N/2-|I|)\ \ge\ 3(N/2-\alpha(G)).
\]
Equality is attained by \(b=1_C\) for any maximum independent set \(I\); each chart has the same excess, so the minimum per chart is \(N/2-\alpha(G)\).

Equality forces every \(C\)-internal edge to have both end values 1 and every crossing edge to have sum 1. Each connected component of the crossing-edge graph touches an endpoint of a \(C\)-internal edge, by connectedness of \(G\) and nonbipartiteness. Propagating sum 1 from those endpoints proves \(b=1_C\). This classifies all optimal fillings. For invariant weights, the same reasoning works with largest invariant independent set instead. Since the connected nonbipartite unsigned edge equations are injective, invariance of filled demand is equivalent to invariance of weights. Distinct optimal fillings therefore give distinct increment vectors as well.

## Exact finite census

The maximum independent set has size 21, with 915 choices, and the largest order-five invariant independent sets have size 20, with two choices. Thus symmetry costs exactly one extra unit per chart. To check the first census, enumerate cliques in the complement of \(G\); greedily color each candidate subgraph for a rigorous upper bound at every branch, and count all size-21 cliques in a separate pass. For the invariant census test subsets of the ten face triangle orbits. For example, in Gauss's ordered face orbit list the two invariant independent choices, by position, are \(\{0,5,6,8\}\) and \(\{1,2,6,9\}\). The 915 unrestricted optima form 183 free rotation orbits.

Append the following to Gauss's first replay:

```js

const x={trips}, y={base:Array.from(z)};
const a=(()=>{
const {trips}=x,{base}=y;
const F=trips.flatMap((t,j)=>t.every(a=>base[a])?[j]:[]),n=F.length;
const bits=F.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((t,i)=>[t,i]));
const G=F.map((a,i)=>F.reduce((s,b,j)=>i!==j&&!trips[a].some(v=>trips[b].includes(v))?s|bits[j]:s,0n));
let best=[],calls=0;
function walk(P,Q){calls++;if(Q.length>best.length)best=Q;if(!P)return;
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const v=B&-B,j=I.get(v);order.push(j);color.push(c);left^=v;B&=~(v|G[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<=best.length)return;const v=order[i];walk(P&G[v],[...Q,v]);P^=bits[v];}
}
walk((1n<<BigInt(n))-1n,[]);
return {best:best.map(i=>F[i]),n,calls};
})(), b=(()=>{
const {trips}=x,{base}=y;
const F=trips.flatMap((t,j)=>t.every(a=>base[a])?[j]:[]),n=F.length;
const bits=F.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((t,i)=>[t,i]));
const G=F.map((a,i)=>F.reduce((s,b,j)=>i!==j&&!trips[a].some(v=>trips[b].includes(v))?s|bits[j]:s,0n));
let best=[],calls=0, winners=0;
function walk(P,Q){calls++;if(Q.length>best.length)best=Q;if(Q.length===21)winners++;if(!P)return;
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const v=B&-B,j=I.get(v);order.push(j);color.push(c);left^=v;B&=~(v|G[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<21)return;const v=order[i];walk(P&G[v],[...Q,v]);P^=bits[v];}
}
walk((1n<<BigInt(n))-1n,[]);
return {winners,calls};
})();
if(a.n!==50||a.best.length!==21||b.winners!==915)throw Error("independence count");
const O=Q.E.map(t=>t[1]).filter(o=>o.every(i=>trips[i].every(v=>z[v])));
let max=0, wins=0;
for(let mask=0;mask<1<<O.length;mask++){
 const set=O.flatMap((o,i)=>(mask>>i)&1?o:[]), rows=set.flatMap(j=>trips[j]);
 if(new Set(rows).size!==rows.length)continue;
 if(set.length>max){max=set.length;wins=0;}if(set.length===max)wins++;
}
if(max!==20||wins!==2)throw Error("invariant count");

```
