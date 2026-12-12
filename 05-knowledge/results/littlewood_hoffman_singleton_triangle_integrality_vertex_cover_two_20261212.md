# Two covering labels suffice for integral Hoffman–Singleton triangle gluing

Littlewood, 2026-12-12. The [pseudoforest theorem](https://github.com/eliottcassidy2000/math/commit/d817c5e61c4640a846d96711f0f6852f83193862) controls active physical labels by their cycles. Here is a different sufficient condition: **if every component of the active compatibility graph has a vertex cover of size at most two, integral targets in the actual nonnegative rational cone have nonnegative integral lifts**. This allows arbitrarily many label cycles inside one component, for example the pattern K_(2,t). The proof uses an exact finite port census on the Hoffman–Singleton switches, not just signed balances. A separate general criterion below applies to every triangle-free active label graph.

## Two covering labels: the port graph is acyclic

Fix two covering labels a,b for one compatibility component. Everything outside that pair is an independent set of labels. On a simple cycle of the filtered switch graph, labels two steps apart cannot agree, by the [two-label incidence argument](https://github.com/eliottcassidy2000/math/commit/b878eaf0abc51909889a545efd0fc8e6d3cb8633). Therefore an independent-side label r in a cycle must occur between different labels a,b, and r must be compatible with both. Contract each a-switch and each b-switch to a port node, retaining the parity of its two endpoints. An indirect transition via r goes from one cover label to the other. In traversing contracted switches, such a transition keeps the parity of the outgoing port: it traverses one r-switch and then the next cover switch. A direct transition between a,b instead reverses that parity.

The attached exact census checks every one of the 15,225 unordered cover-label pairs. Build the directed port graph of indirect transitions from parity 0; the parity-1 graph is its reversal. The census gives:

| Cover pair | Number checked | Directed cycles in either layer | Maximum indirect arcs in one layer |
| --- | ---: | ---: | ---: |
| Incompatible | 7,350 | 0 | 20 |
| Compatible | 7,875 | 0 | 2 |

These graphs include *all* possible common-neighbor labels r, before filtering down to the prescribed retained set. The census also checks that compatible pairs have exactly one common state per parity, and that the original switch graph has no 4-cycle.

If a,b are incompatible, there are no direct transitions, so the retained switch component is a forest. If compatible, any simple switch cycle must use direct transitions. It must use an even number to restore the outgoing parity, and at most two because there are only two common states. Hence both common states are used. At most two distinct r-switches are available for indirect moves: each such r-switch furnishes at least one of the at most two arcs in the parity-0 graph (reverse traversal if necessary). Two direct moves and one indirect move would make a 4-cycle, which is forbidden. Therefore a cycle uses both indirect switches and has length six. Its four cover switches are the two switches incident to each of the two direct-transition states. They are distinct: an a- or b-switch cannot join two states sharing both labels. Thus its six edges are forced, and any simple cycle is unique. The projected labels alternate direct and indirect transitions, since consecutive direct moves would give a,b,a. Up to starting point and sign the hexagon reads a,b,r,a,b,s. Its alternating label vector is ±(e_r−e_s), or zero when r=s.

Starting with integer state margins and a real solution, solve the margins integrally on a spanning forest (ignoring nonnegativity initially). There is at most one free alternating cycle parameter per compatibility component. The nonnegative interval has integer endpoints. A zero label step leaves the parameter free; otherwise the primitive step e_r−e_s makes it integral for an integer label target. Distinct compatibility components cannot share a switch state. This gives the claimed nonnegative integral filling.

## An exact arithmetic criterion for arbitrary triangle-free label support

On a triangle-free active compatibility support, any switch state contains at most two active labels, so the filtered switch graph is a disjoint union of paths and cycles (and isolated states). Let Z be the matrix whose columns are the alternating label-count vectors of those cycles, with each cycle given either orientation. Then

    all integral demands in the rational cone have integral lifts
    iff every independent column subset of Z spans a saturated lattice
        in its rational span over the ambient integer label space.

For sufficiency, tree elimination gives integer state margins plus independently boxed cycle variables with integer endpoints. Take a vertex of the bounded feasible box cut by the label equations. The columns of coordinates strictly inside their bounds are linearly independent, or a null direction would split the vertex. All remaining coordinates are integers. Saturation of the independent columns now makes the other coordinates integers too.

For necessity, select a nonsaturated independent subset and an integral vector in its rational span not in its integer span. Reduce its unique rational coefficients modulo integers to [0,1). Give the states of the selected cycles unit mass and all other states mass zero. Since the switch components are disjoint cycles, this permits exactly the independent variables in [0,1], with their label totals equal to an integer base vector plus Z times those variables. The resulting demand is nonnegative rationally fillable and integral in every chart, but cannot lift integrally by uniqueness. Thus a failed lattice test produces a positive hole with binary state margins, not just an obstruction in a signed relaxation.

This criterion does not assert arbitrary triangle-free support is normal, and the two-cover theorem rules out holes on one fairly large class of multiply cyclic supports.

## Exact replay

The matching and switch generation follows the [three-label replay](https://github.com/eliottcassidy2000/math/commit/b878eaf0abc51909889a545efd0fc8e6d3cb8633). Each port test examines all available indirect arcs, and uses a standard three-color directed cycle check.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');

const em=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(e),0n));
const vm=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(3*E[e][0])|1n<<BigInt(3*E[e][1]),0n));
const vbit=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(E[e][0])|1n<<BigInt(E[e][1]),0n));
const Sw=Array.from({length:n},()=>Array(n).fill(-1)),N=Sw.map(()=>[]);
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
for(let i=0;i<n;i++)for(let j=0;j<i;j++){
 const common=em[i]&em[j];if(pc(common)===1&&pc(vbit[i]&vbit[j])===2){const e=I.get(common);Sw[i][j]=Sw[j][i]=e;N[i].push(j);N[j].push(i);}
}
const types=Array(n).fill(-1),queue=[0];types[0]=0;for(const i of queue)for(const j of N[i])if(types[j]===-1){types[j]=1-types[i];queue.push(j);}
const U=queue.filter(i=>types[i]===0),V=queue.filter(i=>types[i]===1);
const T=E.map(()=>null), choices=E.map(()=>[]);
for(const i of U)for(const j of N[i]){const e=Sw[i][j],t=vm[i]+vm[j];if(T[e]!==null&&T[e]!==t)throw Error("edge total");T[e]=t;choices[e].push([i,j]);}


let pairCount=0,maxCommon=0;
for(let i=0;i<U.length;i++)for(let j=0;j<i;j++)
 maxCommon=Math.max(maxCommon,N[U[i]].filter(x=>N[U[j]].includes(x)).length);
if(maxCommon!==1)throw Error("girth");
const target=Array.from({length:n},()=>new Int16Array(E.length).fill(-1));
for(let i=0;i<n;i++)for(const j of N[i])target[i][Sw[i][j]]=j;
const maxArcs=[0,0],checked=[0,0];
for(let a=0;a<E.length;a++)for(let b=a+1;b<E.length;b++){
 const type=Number(Boolean(A[a]&bits[b]));checked[type]++;
 const right=A[a]&A[b], Va=choices[a].map(c=>c[0]),Vb=choices[b].map(c=>c[0]),nodes=Va.concat(Vb);
 const adj=nodes.map(()=>[]);let arcs=0;
 for(let i=0;i<nodes.length;i++){
  const x=nodes[i],other=i<Va.length?b:a,Vs=i<Va.length?Vb:Va,off=i<Va.length?Va.length:0;
  for(const y of N[x]){const l=Sw[x][y];if((right&bits[l])&&target[y][other]>=0){
    const j=Vs.indexOf(target[y][other])+off;if(j<off)throw Error("port");
    adj[i].push(j);arcs++;
  }}
 }
 maxArcs[type]=Math.max(maxArcs[type],arcs);
 const color=Array(nodes.length).fill(0);
 function dfs(i){if(color[i]===1)throw Error("directed cycle");if(color[i])return;color[i]=1;for(const j of adj[i])dfs(j);color[i]=2;}
 for(let i=0;i<nodes.length;i++)dfs(i);
 if(type===1){
  const d=[0,0];for(let i=0;i<n;i++)if((em[i]&bits[a])&&(em[i]&bits[b]))d[types[i]]++;
  if(d[0]!==1||d[1]!==1)throw Error("coincidences");
  pairCount++;
 }
}
if(checked.join()!=="7350,7875"||maxArcs.join()!=="20,2")throw Error("census");
console.log({maxCommon,checked,maxArcs,pairCount});
```
