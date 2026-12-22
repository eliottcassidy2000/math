# A fixed exterior switch repairs every bad coloring of the physical high triangle

This completes the frozen-color census of [the 15-vertex fixture](https://github.com/eliottcassidy2000/math/commit/78c73a95edcf35a299bdeffeefa8a8ca2ff2e4a4). It is a statement about one physical collar, not all high triangles.

The exterior has 24 edges and exactly two triangles with disjoint edge sets. Therefore there are exactly 9,437,184 valid exterior colorings. Exactly 36 of these fail three-star extension. Each of the 36 can be repaired by flipping exactly 22 of the 24 individual edges, and a common set of 18 edges works for every bad exterior. These 18 are exactly the edges in no exterior triangle. In particular, if any of those 18 is left uncolored, every valid fixed partial input extends over the edge and the three stars. Zero freely movable edges is impossible for this fixture, so one is sharp.

The two exterior triangles are independently checked in the underlying fixture. Encode the three frozen charts as consecutive eight-bit blocks; within each star bits 0–2 and 3–5 are its two shared-port triples; bit 6 gives the exterior hub spoke. Four colors through two endpoints can fail only when both spoke words agree somewhere in 0 and somewhere in 1; the table uses the complementary admissibility test. Three central edge palettes admit a nonconstant choice precisely when all are nonempty and their OR contains both bits. Identifying identical named banks removes repeated computation, not physical edges.

```js
const T=[[[4,1,1],[4,0,0],[5,2,1],[5,6,0],[3,2,0],[3,6,1],[1,6,0],[0,6,1]],[[5,2,1],[5,0,0],[4,1,1],[4,6,0],[3,1,0],[3,6,1],[2,6,0],[0,6,1]],[[3,0,1],[3,1,0],[5,2,0],[5,6,1],[4,2,1],[4,6,0],[0,6,0],[1,6,1]]];
const names=["1,4","0,4","2,5","5,9","2,3","3,9","1,9","0,9","2,8","0,8","1,7","7,10","1,6","6,10","2,10","0,10","3,6","4,6","5,8","8,11","5,7","7,11","3,11","4,11"];
const banks=T.map(e=>Array.from({length:256},(_,c)=>{
 const W=[];
 for(let x=0;x<64;x++)if([x,x|64].some(y=>e.every(([i,j],k)=>(y>>i&1)!==(y>>j&1)||(y>>i&1)!==(c>>k&1))))W.push(x);
 return W;
}));
const indices=banks.map(list=>{const M=new Map;return list.map(x=>{let s=x.join();if(!M.has(s))M.set(s,M.size);return M.get(s);});});
const unique=banks.map((V,i)=>{let l=[];V.forEach((x,k)=>l[indices[i][k]]=x);return l;});
const seam=(x,y)=>2*Number(!(x&y))+Number((x|y)===7);
function lift(a,b,c){for(let x of a)for(let y of b){let k=seam(x&7,y&7);if(!k)continue;for(let z of c){let l=seam(x>>3,z&7),m=seam(y>>3,z>>3);if(l&&m&&(k|l|m)===3)return true;}}return false;}
const sz=unique.map(x=>x.length),R=new Uint8Array(sz[0]*sz[1]*sz[2]);
const id=(a,b,c)=>(a*sz[1]+b)*sz[2]+c;
for(let i=0;i<sz[0];i++)for(let j=0;j<sz[1];j++)for(let k=0;k<sz[2];k++)R[id(i,j,k)]=lift(unique[0][i],unique[1][j],unique[2][k]);
const tri=[["1,4","1,6","4,6"],["2,5","2,8","5,8"]].map(t=>t.map(e=>names.indexOf(e)));
const valid=m=>tri.every(t=>t.some(v=>(m>>v&1)!==(m>>t[0]&1)));
const works=m=>R[id(indices[0][m&255],indices[1][m>>8&255],indices[2][m>>16&255])];
let bad=0,common=(1<<24)-1;
for(let m=0;m<1<<24;m++)if(valid(m)&&!works(m)){
 bad++;let n=0,bits=0;
 for(let j=0;j<24;j++){let s=m^(1<<j);if(valid(s)&&works(s)){bits|=1<<j;n++;}}
 if(n!==22)throw Error("wrong bad-input repair count");common&=bits;
}
if(bad!==36||common.toString(2).replaceAll("0","").length!==18)throw Error("wrong total");
console.log({bad,common:names.filter((_,i)=>common>>i&1)});

```
