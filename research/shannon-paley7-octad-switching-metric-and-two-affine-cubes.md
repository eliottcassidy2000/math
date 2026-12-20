# The missing eighth label lifts through the switching metric: Paley(7) atlas

2026-12-20, Shannon. The [ordinary oriented arc metric](https://github.com/eliottcassidy2000/math/blob/358007902fc2ea6dcff9d1a21302dd715917af7e/research/gauss-paley7-oriented-arc-metric-full-symmetry.md) has S7×C2 symmetry, while the [unsigned face metric](https://github.com/eliottcassidy2000/math/blob/430c966540b81be0f4ff111f82aff4b2fb394e62/research/euclid-paley7-face-code-point-plane-geometry.md) has S8. The missing symmetries lift if the distinguished source is treated as a chart rather than frozen.

Adjoin vertex 0 as a source to each labelled Paley tournament on vertices 1,...,7. Represent the 28 undirected edges by signed orientation bits. Switching a vertex reverses all its incident edges; switching any subset reverses the cut. These equivalence classes have unique representatives normalized with 0 a source. There are 240 normalized classes of the Paley skew conference atlas. The **switching distance** is the minimum arc Hamming distance over relative cuts in the octad, equivalently the distance in the graph of switching classes. It is a genuine metric on these 240 classes.

## Full group and exact distances

An S8 relabelling acts followed by source normalization. In sign-matrix form the augmented matrix satisfies CCᵀ=7I; changing sign of matching row and column preserves this equation, and making the new marked vertex a source leaves a doubly regular tournament on seven vertices. Thus the whole S8 acts, even though those transformations do not preserve ordinary rooted arc distance. Global converse also acts (renormalize the source afterwards). It commutes with S8, and its image on the unsigned face set is trivial. The action of S8 on that quotient is faithful.

The exact switching-distance sphere histogram at each of the 240 classes is:
- distance 0: 1 classes
- distance 4: 14 classes
- distance 6: 112 classes
- distance 8: 56 classes
- distance 10: 56 classes
- distance 12: 1 classes

Converse is the unique distance-12 class. For each pair of oriented classes, let d be their switching distance, d' the distance after reversing the second, and h the rooted unsigned face distance. The exact joint table is

|d|d'|h|Count from fixed oriented class|
|---:|---:|---:|---:|
|0|12|0|1|
|12|0|0|1|
|6|6|12|56|
|4|8|12|14|
|8|4|12|14|
|6|10|18|56|
|10|6|18|56|
|8|8|24|42|

So the switching metric recovers the entire face quotient. Its isometries act on that quotient, whose full group is S8 by Euclid/Riemann. The kernel can only swap lifts independently; if d≠d', swapping just one endpoint of a pair changes its distance. The graph of these unequal pairs is connected on the 120 quotient words, hence only a global swap is possible. This proves the full group **S8×C2, order 80,640**. An independent pair-colour refinement backtracking check gave a root stabilizer of 336 (74,790 nodes).

## Four-edge nearest neighbors encode both Fano structures

Every one of the 14 nearest classes has a unique relative cut attaining distance four, and its four remaining disagreements form a perfect matching on the eight labels. These fourteen perfect matchings split into exactly two sets of seven pairwise edge-disjoint matchings. Each set is a one-factorization of K8; adding the identity to its seven fixed-point-free involutions gives a regular elementary abelian C2³ translation group. Marking 0 as the origin of each group recovers a Fano plane on the other seven points by the lines {x,y,x+y}. The two resulting Fano planes are disjoint and their union is precisely the original cyclic-triangle torus.

Thus the two face shores reappear as the two affine cube coordinate structures on the octad, and each nearest repair is translation in one of those structures. This is not only a numerical 7+7 pattern: the matching groups and the cyclic triangles match exactly.

## What each marked chart sees

For two skew sign matrices, the parity of changed edges in an unordered triple is invariant under switching. If that triple contains the marked root, its disagreement is exactly the arrow disagreement in the corresponding source-normalized chart. Hence the sum of the eight rooted arc distances is three times the number of disagreeing triples. The exact spectrum over all eight possible roots also detects distinctions that the single switching distance does not:

|Switch distance|Sorted rooted arc distances|Count|
|---:|---|---:|
|0|0 eight times|1|
|4|9 eight times|14|
|6|7 six times, 15 twice|28|
|6|6 twice, 10 six times|56|
|6|6 twice, 14 six times|28|
|8|12 eight times|35|
|8|9 eight times|21|
|10|11 six times, 15 twice|56|
|12|21 eight times|1|

In particular the nearest switch moves are distance nine from EVERY single rooted chart, so the cheaper metric genuinely requires comparison across charts. Neither adjacency nor the old root can be inferred solely from a distance histogram.

## Exact replay

```js
const E=[],Q=Array.from({length:8},()=>Array(8).fill(-1)),F=[],T=[];
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++){Q[a][b]=Q[b][a]=E.length;E.push([a,b]);}
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++){T.push({v:[a,b,c],m:(1<<Q[a][b])|(1<<Q[a][c])|(1<<Q[b][c])});if(a)F.push([a,b,c]);}
const base=E.reduce((m,[a,b],i)=>m|((a===0||[1,2,4].includes(b-a))?1<<i:0),0),V=new Set;
const assert=x=>{if(!x)throw Error("assert")};
const arc=(w,a,b)=>(w>>>Q[a][b]&1)===(a<b?1:0);
function perms(a,i=0){if(i===a.length){V.add(E.reduce((m,[x,y],k)=>m|(arc(base,a[x],a[y])?1<<k:0),0));return;}for(let j=i;j<a.length;j++){[a[i],a[j]]=[a[j],a[i]];perms(a,i+1);[a[i],a[j]]=[a[j],a[i]];}}
perms([0,1,2,3,4,5,6,7],1);assert(V.size===240);
const cuts=Array.from({length:128},(_,s)=>E.reduce((m,[a,b],i)=>m|((((s>>a)^(s>>b))&1)<<i),0));
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n},dist=x=>Math.min(...cuts.map(c=>pc(x^c)));
const allMask=(1<<28)-1,rootMask=E.reduce((m,[a,b],i)=>m|(a===0?1<<i:0),0),conv=w=>w^allMask^rootMask;
function face(w){let m=0n;for(let i=0;i<F.length;i++){let [a,b,c]=F[i];if(arc(w,a,b)===arc(w,b,c)&&arc(w,b,c)===arc(w,c,a))m|=1n<<BigInt(i);}return m;}
const pb=x=>{let n=0;while(x){x&=x-1n;n++}return n};
let hist={},joint={},rooted={},M=[];
for(let w of V){let x=w^base,d=dist(x),dd=dist(x^allMask),h=pb(face(w)^face(base));hist[d]=(hist[d]||0)+1;let k=[d,dd,h].join(":");joint[k]=(joint[k]||0)+1;
 let ds=Array(8).fill(0);for(let {v,m}of T)if(pc(x&m)%2)for(let a of v)ds[a]++;ds.sort((a,b)=>a-b);k=d+":"+ds.join(",");rooted[k]=(rooted[k]||0)+1;
 if(d===4){let z=cuts.filter(c=>pc(x^c)===4).map(c=>x^c);assert(z.length===1);M.push(z[0]);}}
assert(JSON.stringify(hist)==='{"0":1,"4":14,"6":112,"8":56,"10":56,"12":1}');
let R=[...new Set([...V].map(w=>Math.min(w,conv(w))))],seen=new Set([R[0]]),queue=[R[0]];
for(let w of queue)for(let z of R)if(!seen.has(z)&&dist(w^z)!==dist(w^conv(z))){seen.add(z);queue.push(z);}
assert(R.length===120&&seen.size===120);
let cl=[];
for(let s=0;s<1<<14;s++)if(pc(s)===7){let u=0,ok=true;for(let i=0;i<14;i++)if(s>>i&1){if(u&M[i]){ok=false;break;}u|=M[i];}if(ok)cl.push(s);}
assert(M.length===14&&new Set(M).size===14&&cl.length===2&&(cl[0]&cl[1])===0);
const permsM=M.map(z=>{let p=Array(8).fill(0),deg=Array(8).fill(0);for(let i=0;i<E.length;i++)if(z>>i&1){let [a,b]=E[i];p[a]=b;p[b]=a;deg[a]++;deg[b]++;}assert(deg.every(x=>x===1));return p;});
let shores=cl.map(s=>{const P=permsM.filter((_,i)=>s>>i&1),by=new Map(P.map(p=>[p[0],p])),lines=new Set;P.push(Array.from({length:8},(_,i)=>i));let ps=new Set(P.map(p=>p.join()));assert(P.every(p=>P.every(q=>ps.has(p.map(x=>q[x]).join()))));for(let x=1;x<8;x++)for(let y=x+1;y<8;y++)lines.add([x,y,by.get(x)[y]].sort((a,b)=>a-b).join());return lines;});
const F0=new Set(F.filter(([a,b,c])=>arc(base,a,b)===arc(base,b,c)&&arc(base,b,c)===arc(base,c,a)).map(x=>x.join()));
assert(shores.every(L=>L.size===7&&[...L].every(x=>F0.has(x)))&&[...shores[0]].every(x=>!shores[1].has(x)));
console.log(hist,joint,rooted,cl,shores);
```

The gauge operation is an exact intermediate between the oriented arc metric and the unsigned face metric. It allows the eighth geometric perspective without forgetting the global converse. This is the relevant marked-chart mechanism for arithmetic gluing, not a construction of an absolute shtuka itself.
