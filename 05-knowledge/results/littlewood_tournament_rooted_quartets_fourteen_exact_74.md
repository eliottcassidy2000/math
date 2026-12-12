# Fourteen nonroot labels need exactly 74 rooted signed quartets

Littlewood, 2026-12-12. Continue the [thirteen-label exact chart](https://github.com/eliottcassidy2000/math/commit/6bdc919b1a33c63594d95455c2ef9f3ebbc82bb8). For a total order in the known all-one determinant fibre, a fixed bank of rooted signed four-cycle reports needs **74** probes on fourteen nonroot labels, with the order recovered up to reversal. The witness partitions the 91 comparisons into fifteen pentagons and two connected eight-edge components.

Each component of a successful disconnected bank is non-permutation, so it has at least five comparisons; every size-five component is a pentagon, by the [small-obstruction criterion](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0). If there were 18 components, 17 would have size five and the remaining one size six. Every comparison vertex in the physical $K_{14}$ has odd degree 13; the pentagons contribute only even degrees. The six-edge component would need to hit all fourteen vertices with odd degree, impossible even without using connectedness. Hence there are at most 17 components, requiring $91-17=74$ reports.

In the explicit bank below, use a spanning tree of the line graph within each component. Parity union-find rejects a transitive orientation of the comparison graph or its complement in **all 65,535** proper unions up to complement. Thus no union is the difference of two orders, so the lower bound is attained.

```js
const m=14;
const cycles=[[3,4,12,13,6],[0,5,11,6,8],[3,7,6,9,10],[0,2,13,10,7],[0,3,8,13,11],[2,6,5,12,7],[0,1,9,4,6],[1,4,11,2,10],[1,2,9,12,6],[5,7,9,11,8],[0,10,11,3,12],[2,4,10,8,12],[3,5,4,8,9],[1,5,2,3,13],[0,4,13,5,9]];
const extras=[[[0,13],[1,3],[1,7],[2,8],[4,7],[7,8],[7,13],[9,13]],[[1,8],[1,11],[1,12],[5,10],[6,10],[7,11],[10,12],[11,12]]];
const bank=cycles.map(c=>c.map((a,i)=>[a,c[(i+1)%c.length]])).concat(extras);
const pairs=[],id=Array.from({length:m},()=>[]);
for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)id[i][j]=id[j][i]=pairs.push([i,j])-1;
const bit=i=>1n<<BigInt(i),full=bit(pairs.length)-1n;
let seen=0n;
const parts=bank.map(e=>{
 let s=0n;const reached=new Set(e[0]);for(let q=0;q<e.length;q++)for(const [a,b] of e)
  if(reached.has(a)||reached.has(b)){reached.add(a);reached.add(b);}
 for(const [a,b] of e){
   if(!reached.has(a)||!reached.has(b))throw Error("not connected");
   const z=bit(id[a][b]);if(seen&z)throw Error("overlap");seen|=z;s|=z;
 }return s;
});
if(seen!==full)throw Error("partition");
const tests=[];
for(let a=0;a<m;a++)for(let b=0;b<m;b++)if(b!==a)for(let c=b+1;c<m;c++)if(c!==a){
 const i=id[a][b],j=id[a][c],k=id[b][c],s=Number(a>b)^Number(a>c);
 tests.push([i,j,bit(i)|bit(j),bit(k),s]);
}
function contradiction(mask){
 const p=Int16Array.from({length:pairs.length},(_,i)=>i),v=new Uint8Array(pairs.length);
 for(const [x,y,sides,base,sgn] of tests){
  if((mask&sides)!==sides||mask&base)continue;
  let i=x,j=y,t=sgn;
  while(p[i]!==i){t^=v[i];i=p[i];}while(p[j]!==j){t^=v[j];j=p[j];}
  if(i===j){if(t)return true;}else{p[i]=j;v[i]=t;}
 }return false;
}
const U=new Array(1<<(parts.length-1)).fill(0n);
for(let j=1;j<U.length;j++){
 const h=j&-j,g=U[j^h]|parts[31-Math.clz32(h)];U[j]=g;
 if(!contradiction(g)&&!contradiction(full^g))throw Error("unrejected union "+j);
}
if(U.length-1!==65535)throw Error("union count");
```
