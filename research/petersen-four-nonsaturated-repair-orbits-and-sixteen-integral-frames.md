# Four new three-repair types make the sixteen-frame Petersen atlas possible

The [exact sixteen-frame result](https://github.com/eliottcassidy2000/abstract-structures/blob/6a6ac5823c96496e9a26c03b2e929b83e67a6dc8/abstract-concepts/petersen-exact-sixteen-integral-repair-frames.md) closes the budget when a drawing can handle three repairs instead of four. Here is a classification of the needed three-repair phenomena, and an independent sixteen-frame certificate. A repair deletes two edges and leaves the existing drawing plane. A frame is a generic drawing with named edges and no relocation after deletion.

**Classification.** Excluding triples already contained in a four-repair frame, there are exactly **four automorphism orbits of good crossing patterns that serve exactly three repairs**. Every orbit is realizable with straight integer-length edges between integer-coordinate vertices. Together they give 260 distinct three-repair sets not contained in the [60 saturated four-repair blocks](https://github.com/eliottcassidy2000/math/blob/08713f40ccf48d4b0f49b920ab2f7104d212c740/research/petersen-eighteen-pinned-drawings-cover-all-planar-repairs.md).

| Three-crossing representative (edge indices) | Crossing graph | New three-repair sets |
|---|---|---:|
| (0,1), (0,4), (1,13) | path | 120 |
| (0,1), (0,4), (1,14) | path | 60 |
| (0,1), (0,11), (1,9) | path | 60 |
| (0,1), (0,13), (1,13) | triangle | 20 |

## Why three crossings suffice for the classification

The crossing graph has no one-edge cover, since Petersen remains nonplanar after any one original edge is deleted. If the crossing graph has no pair of disjoint edges, its nonisolated part is a triangle or star, and the star is ruled out. Otherwise start with two disjoint crossing pairs. Their two-vertex covers are the four pairs that choose one endpoint from each. An extra crossing outside those four vertices discards at least two of the four covers. Among the four vertices an extra crossing discards one cover, and distinct extra crossings discard different covers. Thus when exactly three covers survive, there is exactly one extra crossing and the crossing graph is a three-edge path. Good drawings and generic straight drawings are covered by these cases.

Enumerate three pairs of disjoint Petersen edges, require exactly three legal two-edge cuts, and remove patterns whose three cuts already lie in a saturated block. The five-label action leaves **12 candidate orbits**. For each, planarize the three crossings. A shared crossed edge can meet its two crossings in either order, so the test checks both orders on each such edge. Alternating rotations at crossing vertices and either rotation at each cubic vertex leave 2¹³ assignments per choice of order. A spherical assignment must have 21−13+2=10 face cycles. Exactly the four listed orbits pass. The certificate below also checks generic straight coordinates for all four, including that no two recorded crossing points coincide. Those coordinates are not yet distance-integral; the density theorem of [Corvaja, Turchet and Zannier](https://link.springer.com/article/10.1007/s10711-025-01019-0) supplies rational coordinates with rational distances to up to three already placed neighbors, in arbitrarily small prescribed neighborhoods. The cubic degree bounds the number of neighbors and a common denominator clears all coordinates and lengths without changing crossings.

## A second sixteen-frame atlas

Twelve saturated frames and four from the new triple orbits partition all 60 repairs in the certificate below. Fifteen frames would have to partition all 60 repairs into four-repair sets, which [the exact saturated cover replay](https://github.com/eliottcassidy2000/math/blob/08713f40ccf48d4b0f49b920ab2f7104d212c740/research/petersen-eighteen-pinned-drawings-cover-all-planar-repairs.md) rules out. Thus the result is sharp with or without integer-length requirements, but relies on being able to switch to a different pinned frame for different repairs.

```js
const {p,E}={"best":2,"p":[[67,44],[9,38],[19,24],[4,36],[2,54],[15,5],[4,47],[46,40],[10,15],[35,42]],"E":[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]],"bend":[[0,5]]};
const makeBase=(p,E)=>{
 const norm=(a,b)=>a<b?`${a},${b}`:`${b},${a}`,D=(i,j,k)=>(p[j][0]-p[i][0])*(p[k][1]-p[i][1])-(p[j][1]-p[i][1])*(p[k][0]-p[i][0]);let cs=[];
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){const [a,b]=E[i],[c,d]=E[j];if(D(a,b,c)*D(a,b,d)<0&&D(c,d,a)*D(c,d,b)<0)cs.push([i,j]);}
 const L=Array.from({length:10},(_,i)=>i<5?norm(i,(i+2)%5):norm((i+3)%5,(i+4)%5));
 const orbit=new Map;
 function rec(l,used){if(l.length===5){const V=L.map(x=>{const [a,b]=x.split(",").map(Number);return L.indexOf(norm(l[a],l[b]));});const e=E.map(([a,b])=>E.findIndex(([i,j])=>norm(i,j)===norm(V[a],V[b])));if(e.some(x=>x<0))throw Error("bad automorphism");
 const m=cs[0].flatMap(i=>cs[1].map(j=>norm(e[i],e[j]))).sort(),key=m.join(";");if(!orbit.has(key))orbit.set(key,{m,l});return;}for(let i=0;i<5;i++)if(!(used>>i&1))rec([...l,i],used|1<<i);}
 rec([],0);const opts=[...orbit.values()],repairs=[...new Set(opts.flatMap(o=>o.m))];const ids=new Map(repairs.map((e,i)=>[e,i]));const by=repairs.map((e,i)=>opts.map((o,j)=>o.m.includes(e)?j:-1).filter(i=>i>=0));const bm=opts.map(o=>o.m.reduce((a,r)=>a|1n<<BigInt(ids.get(r)),0n));

 return {cs,L,opts,repairs,bm,ids};
};
const fresh=(a,E)=>{
 const F=[],A=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++){F.push([i,j]);if(E[i].every(v=>!E[j].includes(v)))A.push([i,j]);}
 const norm=(x,y)=>x<y?`${x},${y}`:`${y},${x}`, perm=[];
 function mk(l){if(l.length===5){perm.push(l);return;}for(let i=0;i<5;i++)if(!l.includes(i))mk([...l,i]);}mk([]);
 const maps=perm.map(l=>{const V=a.L.map(x=>{const [x1,x2]=x.split(",").map(Number);return a.L.indexOf(norm(l[x1],l[x2]));});return E.map(([i,j])=>E.findIndex(([u,v])=>norm(u,v)===norm(V[i],V[j])));});
 const seen=new Set(), opts=new Map(a.opts.map(o=>[o.m.join(";"),o])), reps=[];
 const key=C=>C.map(e=>norm(...e)).sort().join(";");
 function spherical(C){
 const hit=E.map((_,i)=>C.flatMap((c,j)=>c.includes(i)?[j]:[]));const dbl=hit.map((x,i)=>x.length===2?i:-1).filter(x=>x>=0);
 for(let flips=0;flips<1<<dbl.length;flips++){
 const dart=Array.from({length:13},()=>[]), arms=[[],[],[]];let id=0;
 for(let e=0;e<15;e++){
 let h=hit[e].slice(),fi=dbl.indexOf(e);if(fi>=0&&(flips>>fi&1))h.reverse();
 let path=[E[e][0],...h.map(x=>x+10),E[e][1]],base=id;
 for(let j=0;j+1<path.length;j++){dart[path[j]].push(id);dart[path[j+1]].push(id+1);id+=2;}
 h.forEach((q,j)=>arms[q].push([base+2*j+1,base+2*j+2]));
 }
 for(let j=0;j<3;j++){const [[a1,b],[c,d]]=arms[j];dart[10+j]=[a1,c,b,d];}
 const rr0=new Uint8Array(id),rr1=new Uint8Array(id),at=new Uint8Array(id),pass=new Uint16Array(id);
 dart.forEach((d,i)=>{for(let j=0;j<d.length;j++){at[d[j]]=i;rr0[d[j]]=d[(j+1)%d.length];rr1[d[j]]=d[(j+d.length-1)%d.length];}});
 for(let m=0;m<8192;m++){let faces=0;for(let j=0;j<id;j++)if(pass[j]!==m+1){faces++;for(let x=j;pass[x]!==m+1;){pass[x]=m+1;let y=x^1;x=(m>>at[y]&1)?rr0[y]:rr1[y];}}if(faces===10)return [flips,m];}
 } return null;
 }
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++){
 const C=[A[i],A[j],A[k]],key0=key(C);if(seen.has(key0))continue;
 const covers=F.filter(f=>C.every(e=>e.some(x=>f.includes(x)))).map(f=>norm(...f)); if(covers.length!==3||covers.some(c=>!a.ids.has(c)))continue;
 for(const l of maps)seen.add(key(C.map(e=>e.map(x=>l[x]))));
 if(a.opts.some(o=>covers.every(c=>o.m.includes(c))))continue;
 const witness=spherical(C);reps.push({C,covers,witness});if(!witness)continue;
 for(let j=0;j<maps.length;j++){const l=maps[j];const m=covers.map(c=>norm(...c.split(",").map(i=>l[+i]))).sort(),k=m.join(";");if(!opts.has(k))opts.set(k,{m,l:perm[j],C,witness});}
 }
 return {opts:[...opts.values()],reps,repairs:a.repairs};
};
const detcheck=(w,E)=>{
const key=(i,j)=>i<j?`${i},${j}`:`${j},${i}`, cross=(u,v)=>u[0]*v[1]-u[1]*v[0],sub=(u,v)=>u.map((x,i)=>x-v[i]);
return w.map(({p,T})=>{const D=(a,b,c)=>cross(sub(p[b],p[a]),sub(p[c],p[a]));for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++)if(!D(i,j,k))throw Error("collinear");let hits=[],X=[];
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++){const [a,b]=E[i],[c,d]=E[j];if(D(a,b,c)*D(a,b,d)<0&&D(c,d,a)*D(c,d,b)<0){hits.push(key(i,j));const u=sub(p[b],p[a]),v=sub(p[d],p[c]);const q=cross(u,v),n=cross(sub(p[c],p[a]),v);X.push([p[a][0]*q+u[0]*n,p[a][1]*q+u[1]*n,q]);}}
if(String(hits.sort())!==String(T.map(e=>key(...e)).sort()))throw Error("wrong crossing");
for(let i=0;i<X.length;i++)for(let j=0;j<i;j++)if(X[i].slice(0,2).every((z,k)=>z*X[j][2]===X[j][k]*X[i][2]))throw Error("triple concurrency");
return hits;});
};
const straight=[{"T":[[0,1],[0,11],[1,9]],"best":0,"p":[[11,121],[46,44],[53,58],[54,63],[60,132],[18,59],[34,17],[72,122],[20,23],[117,103]]},{"T":[[0,1],[0,13],[1,13]],"best":0,"p":[[32,74],[132,38],[111,97],[-17,109],[42,82],[35,72],[108,32],[125,46],[56,23],[96,93]]},{"T":[[0,1],[0,4],[1,13]],"best":0,"p":[[69,37],[51,104],[114,149],[23,95],[-80,19],[-10,33],[92,95],[128,71],[21,50],[102,36]]},{"T":[[0,1],[0,4],[1,14]],"best":0,"p":[[122,134],[23,46],[30,105],[1,19],[-19,124],[85,100],[30,70],[41,85],[122,-29],[70,93]]}];
const atlas=[{"m":["0,4","0,6","4,7","6,7"],"l":[0,1,2,3,4]},{"m":["11,12","12,13","8,11","8,13"],"l":[0,1,2,4,3]},{"m":["2,11","2,7","5,11","5,7"],"l":[0,1,3,2,4]},{"m":["0,1","0,13","1,11","11,13"],"l":[0,2,3,1,4]},{"m":["0,10","0,9","7,10","7,9"],"l":[1,0,3,2,4]},{"m":["1,13","1,6","5,6"],"l":[0,3,1,4,2],"C":[[0,1],[0,11],[1,9]],"witness":[0,2519]},{"m":["2,5","2,9","9,13"],"l":[0,3,2,4,1],"C":[[0,1],[0,11],[1,9]],"witness":[0,2519]},{"m":["2,4","2,8","4,9","8,9"],"l":[0,1,4,2,3]},{"m":["0,14","0,8","8,14"],"l":[1,0,3,2,4],"C":[[0,1],[0,13],[1,13]],"witness":[3,1396]},{"m":["1,14","1,3","3,4","4,14"],"l":[1,3,4,2,0]},{"m":["11,14","2,14","2,3","3,11"],"l":[2,4,3,1,0]},{"m":["10,12","5,12","5,8","8,10"],"l":[1,0,4,2,3]},{"m":["1,12","1,4","4,6","6,12"],"l":[0,2,4,1,3]},{"m":["5,10","5,14","6,10","6,14"],"l":[3,2,4,1,0]},{"m":["10,13","3,13","3,9","9,10"],"l":[3,1,4,2,0]},{"m":["3,12","3,7","7,12"],"l":[1,0,4,2,3],"C":[[0,1],[0,13],[1,13]],"witness":[3,1396]}];
const a=makeBase(p,E), b=fresh(a,E);
if(b.reps.length!==12||b.reps.filter(r=>r.witness).length!==4||b.opts.length!==320)throw Error("orbit count");
detcheck(straight,E);
const options=new Set(b.opts.map(z=>z.m.join(";")));
if(atlas.length!==16||atlas.filter(r=>r.m.length===4).length!==12||
 atlas.some(r=>!options.has(r.m.join(";"))) ||
 new Set(atlas.flatMap(r=>r.m)).size!==60)throw Error("atlas");
console.log(b.reps.filter(r=>r.witness));
```
