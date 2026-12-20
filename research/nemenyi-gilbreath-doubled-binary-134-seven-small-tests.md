# Seven small prime tests suffice for the doubled Gilbreath row 134

On the first **524,288** odd-prime half-gaps, the standard four-wide bands, parities and starting prime 3, with only the seven divisibility tests **{3,5,7,11,13,17,19}**, force the same entire **binary row 134** and preserve the earlier leading wall. No exact gap magnitude or checkpoint or final prime is given. The ending prime of the actual reference is 7,754,113. The result strengthens the sufficient prime-test sets from [Weil's doubled-prefix certificate](https://github.com/eliottcassidy2000/math/blob/0ae549b0cf5ee527ca9fa0e4e64f990049de9efe/research/weil-gilbreath-doubled-prefix-zero-queries-binary-row134.md) and [the unchanged nine-test panel](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md). It does not assert that seven tests are minimal. The deadline is sharp: the observed tape itself has two heights 2 at row 133, and binary rows cannot become nonbinary.

The wheel graph is pruned in both directions without supplying a terminal location. Its singleton layers split the surviving paths into independent sections. Give each section a variable with one option per admissible path. Each cell computes a function of those variables, and each fold applies absolute difference pointwise using a reduced ordered multiway decision diagram. Constant functions can be collapsed, and equal children are shared. This keeps valid joint choices, not the Cartesian product of the per-gap marginal ranges. The implementation starts from the supplied bands after reachability pruning, not from the true heights at optional sites. The conventional prime sieve in the fixture is only how the actual input bands are supplied to this replay.

| Row | Nonconstant cells | Largest allowed height | Cells that can exceed 1 |
|---:|---:|---:|---:|
| 128 | 5 | 3 | 5 |
| 129 | 5 | 3 | 5 |
| 130 | 2 | 3 | 2 |
| 131 | 2 | 2 | 2 |
| 132 | 1 | 2 | 1 |
| 133 | 2 | 2 | 2 |
| 134 | 0 | 1 | 0 |

Here a cell that can exceed 1 is counted once, even when it has several such values. Mutually incompatible high cells need not be realizable together. The common row and leading-wall checks concern all admissible completions.

## Replay

Use `sparse` and `fixture` from the pinned Weil note. For `wheelSections` and `exactDiagram` below, see also their original forms in [the finite query-frontier calculation](https://github.com/eliottcassidy2000/math/blob/f8f3c1066bbe2337204cf8c2d4a10cd76f02eba9/research/nemenyi-gilbreath-row110-exact-wheel-query-frontier.md).

```js
function wheelSections(limit,N=524288){
const {lo,hi,raw}=fixture(N),A=lo.slice(), M=new Uint8Array(4+2*hi.reduce((a,b)=>a+b,0)).fill(1);
for(let p=3;p<=limit;p+=2)if(M[p])for(let i=p+p;i<M.length;i+=p)M[i]=0;
const g=sparse(lo,hi,M),sections=[],groups=[];
for(let z=1;z<g.bnd.length;z++){
 const a=g.bnd[z-1],b=g.bnd[z];if(b===a+1)continue;
 const options=[];function go(i,s,v){if(i===b){options.push(v);return;}const X=g.back[i+1],m=A[i];
 if(lo[i]===m&&X.includes(s))go(i+1,s,v);if(hi[i]===m+2&&X.includes(s+1))go(i+1,s+1,v|(1<<(i-a)));}
 if(b-a>29)throw Error("section long");go(a,g.back[a][0],0);if(options.length===1)continue;
 const ref=raw.slice(a,b).reduce((z,x,j)=>z|((x!==A[a+j]?1:0)<<j),0);
 const s={a,b,options,ref};sections.push(s);
 if(!groups.length||a-groups.at(-1).at(-1).b>=110)groups.push([s]);else groups.at(-1).push(s);
}
if(g.back[raw.length]?.length!==1)throw Error("terminal");
return {raw,A,fixed:lo,groups,sections};
}
function exactDiagram(raw,A,sections,d=110){
let V=Uint32Array.from(raw),W=new Uint32Array(V.length),nodes=[],intern=[],maxs=[],pair=new Map();
function mux(v,k){
 if(k.every(x=>x===k[0]))return k[0];
 const table=intern[v]??(intern[v]=new Map()),s=k.join(),old=table.get(s);if(old!==undefined)return old;
 const id=nodes.length+256;nodes.push([v,k]);maxs.push(Math.max(...k.map(x=>x<256?x:maxs[x-256])));table.set(s,id);return id;
}
function ab(x,y){
 if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);
 if(x>y){const z=x;x=y;y=z;}
 const k=y*(y+1)/2+x, r=pair.get(k);if(r!==undefined)return r;
 const a=x<256?null:nodes[x-256],b=y<256?null:nodes[y-256];
 const v=Math.min(a?a[0]:Infinity,b?b[0]:Infinity),sz=sections[v].options.length,cs=new Array(sz);
 for(let j=0;j<sz;j++)cs[j]=ab(a&&a[0]===v?a[1][j]:x,b&&b[0]===v?b[1][j]:y);
 const z=mux(v,cs);pair.set(k,z);return z;
}
for(let i=0;i<sections.length;i++){
 const {a,b,options}=sections[i];for(let j=a;j<b;j++)V[j]=mux(i,options.map(z=>A[j]+2*(z>>(j-a)&1)));
}
let walls=[],hist=[],max=0, trace=[];
for(let t=0;t<=d;t++){
 const h=V[0]<256?V[0]:maxs[V[0]-256];if(h>1)walls.push([t,V[0],h]);
 if(t===d)break;
 let v=0,cap=0,hot=0;for(let i=0;i<raw.length-t-1;i++){W[i]=ab(V[i],V[i+1]);v+=+(W[i]>=256);const u=W[i]<256?W[i]:maxs[W[i]-256];cap=Math.max(cap,u);hot+=+(u>1);} if(t+1>=128)trace.push([t+1,v,cap,hot]);
 if((t+1)%10===0)hist.push([t+1,v,nodes.length,pair.size]);if(nodes.length>4e6)throw Error(hist);
 [V,W]=[W,V];
}
const out=[];for(let i=0;i<raw.length-d;i++)if(V[i]>=256)out.push([i,V[i]]);
const active=new Set,seen=new Set;function scan(id){if(id<256||seen.has(id))return;seen.add(id);const [v,cs]=nodes[id-256];active.add(v);for(const u of cs)scan(u);}
for(const [,id] of out)scan(id);for(const [,id] of walls)scan(id);
const used=[...active].sort((a,b)=>a-b),vars=used.map(v=>({...sections[v],v}));
const proof=[...seen].sort((a,b)=>a-b).map(id=>[id,...nodes[id-256]]);
return {out,walls,vars,proof,hist,count:nodes.length,trace};
}

const g=wheelSections(19),r=exactDiagram(g.fixed,g.A,g.sections,134);
const expect=[[128,5,3,5],[129,5,3,5],[130,2,3,2],[131,2,2,2],[132,1,2,1],[133,2,2,2],[134,0,1,0]];
if(r.out.length||r.walls.length||JSON.stringify(r.trace)!==JSON.stringify(expect))throw Error(r.trace);

```

This certifies a second finite prefix under a small wheel. It does not show indefinite renewal or rule out an obstruction at the leading wall at a later depth.
