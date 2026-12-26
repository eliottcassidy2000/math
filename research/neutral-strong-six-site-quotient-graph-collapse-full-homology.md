# All seventeen low-order invariant neutral quotients: graph collapse and full H_1

Follow-up to [the 60 independent incident-pair windings](https://github.com/eliottcassidy2000/math/commit/5e7dc010b62b56cafd1231dc34590a2c850f400f) and [Littlewood's complement-invariant census](https://github.com/eliottcassidy2000/each-problem/commit/8dc0af2ec884d982a12bc85509c67fe798a52ef0). The question left by the winding lattice is what lies in the kernel. Here the strong invariant components through order 6 can all be collapsed geometrically to graphs.

**Strong H=37 quotient is homotopy equivalent to a bouquet of 811 circles.** Its 1170 squares can be removed sequentially by elementary collapse of each square with an edge belonging to no other remaining square. There are no 3-cubes. The residue graph is connected, has 1800 vertices and 2610 edges, giving free fundamental group of rank 811. Consequently H_1=Z^811, all higher homology zero. The exact joint winding image is the parity lattice Z^60 from our previous theorem. Its kernel on H_1 is a free direct summand of rank **751** (the quotient image is free), not torsion. Thus the 60 independent circle classes are a rich but far from complete winding register.

The graph-collapse algorithm applies to **every strong complement-invariant quotient on n≤6** in the peer census. The full results are below (one row per common numerical type, masks as in the preceding proof).

| n | H | quotient vertices | edges | squares | cubes | H_1 free rank | H_2 free rank |
|---:|---:|---:|---:|---:|---:|---:|---:|
|3|1|3|3|0|0|1|0|
|4|1 or5|12|18|3|0|4|0|
|5|1|60|120|45|0|16|0|
|5|9|120|180|0|0|61|0|
|6|1|360|900|540|45|56|10|
|6|23 (six components)|120|240|120|15|16|0|
|6|29|1080|1620|0|0|541|0|
|6|37|1800|3780|1170|0|811|0|
|6|41|360|540|0|0|181|0|
|6|43 (two components)|360|720|270|45|136|0|

All H_3 vanish and no homology torsion occurs in this finite census. The strong rows, H>1, are actual bouquet homotopy types; the n=6 transitive quotient is special, with H_2=Z^10 and no collapse to a graph. In the H=23 strong components the rank-16 winding map in the previous note detects the full H_1 rationally, in contrast to H37's large kernel. This is not an all-order theorem about neutral component topology.

## Certificate
Every neutral cube varies a matching. For n≤6 a fixed 2-face can lie in at most one 3-cube, since the two free edges have four distinct endpoints and extending a matching of size 2 needs the unique edge on the remaining two endpoints. Quotienting by converse does not create additional 3-cube cofaces: lifts of a fixed face cannot have a nontrivial complement stabilizer, as not all arc coordinates vary. Thus each 3-cube has a free square; remove one independently from each. Then peel squares along any edge with only one incident remaining square. Every such move is an elementary collapse, preserving homotopy type. For each strong quotient every square disappears (not just under algebraic pivoting). Traversing a 1-skeleton retains connectedness, so Euler characteristic gives the bouquet rank.

For the transitive n=6 row, algebraic unit pivot elimination on integer square boundaries in the graph's fundamental-cycle basis has rank485; all leftover rows are zero. Thus H1 has rank541−485=56 without torsion. The 45 cube boundaries are independent and primitive in the square chain lattice (each has a private square), hence H3=0 and H2 free of rank 540−485−45=10. The same method checks the smaller transitive rows. Higher dimensions are absent.

## Exact finite replay
This uses only Hamilton subset DP, actual cube vertices, and free-face counts. The quotient is built directly by min(mask,full^mask).

```js
function homology(n,root){
 let es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);let m=es.length,full=(1<<m)-1,cache=new Map();
 function H(mask){if(cache.has(mask))return cache.get(mask);let out=Array(n).fill(0);for(let i=0;i<m;i++){let [a,b]=es[i];if(mask>>i&1)out[a]|=1<<b;else out[b]|=1<<a}let dp=new Int32Array((1<<n)*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let s=1;s<1<<n;s++)for(let v=0;v<n;v++){let z=dp[s*n+v];if(!z)continue;let q=out[v]&~s;while(q){let l=q&-q,u=31-Math.clz32(l);dp[(s|l)*n+u]+=z;q^=l}}let h=0;for(let i=0;i<n;i++)h+=dp[((1<<n)-1)*n+i];cache.set(mask,h);return h}
 const rep=x=>Math.min(x,full^x);let q=[rep(root)],seen=new Set(q),tree=new Set(),edgeList=[],Ekey=(x,y)=>Math.min(x,y)*32768+Math.max(x,y),h=H(root);
 for(let i=0;i<q.length;i++){let x=q[i];for(let e=0;e<m;e++){let y=rep(x^(1<<e));if(H(y)!==h)continue;if(!seen.has(y)){seen.add(y);q.push(y);tree.add(Ekey(x,y))}if(x<y)edgeList.push([x,y])}}
 let chords=new Map;for(let [x,y] of edgeList){let key=Ekey(x,y);if(!tree.has(key))chords.set(key,chords.size)}
 let pairs=[];for(let e=0;e<m;e++)for(let f=e+1;f<m;f++)if(!es[e].some(x=>es[f].includes(x)))pairs.push([e,f]);
 let faces=[];for(let x of q)for(let [e,f] of pairs){let w=[x,rep(x^(1<<e)),rep(x^(1<<e)^(1<<f)),rep(x^(1<<f))];if(x!==Math.min(...w)||w.some(y=>!seen.has(y)))continue;let row=new Map;for(let i=0;i<4;i++){let a=w[i],b=w[(i+1)%4],c=chords.get(Ekey(a,b));if(c!==undefined)row.set(c,(row.get(c)??0)+(a<b?1:-1))}faces.push({row,edges:w.map((a,i)=>Ekey(a,w[(i+1)%4])),verts:w.sort((a,b)=>a-b)})}
 let triples=[];for(let [e,f] of pairs)for(let g=f+1;g<m;g++)if(!es[g].some(x=>es[e].includes(x)||es[f].includes(x)))triples.push([e,f,g]);let cubes=[],nc=0;for(let x of q)for(let [e,f,g] of triples){let w=Array.from({length:8},(_,i)=>rep(x^(i&1?1<<e:0)^(i&2?1<<f:0)^(i&4?1<<g:0)));if(x===Math.min(...w)&&w.every(y=>seen.has(y))){nc++;cubes.push({x,es:[e,f,g]})}}
 return {q,edgeList,chords,faces,nc,h,cubes,rep}
}
function modRank(rows,p){let inv=x=>{let a=1,b=x,k=p-2;while(k){if(k&1)a=a*b%p;b=b*b%p;k>>=1}return a};let basis=new Map;for(let row of rows){let v=new Map([...row].filter(x=>x[1]).map(([i,x])=>[i,(x+p)%p]));while(v.size){let i=Math.min(...v.keys()),a=v.get(i);if(!basis.has(i)){let c=inv(a);for(let [j,x] of v)v.set(j,x*c%p);basis.set(i,v);break}for(let [j,x] of basis.get(i)){let s=((v.get(j)??0)-a*x)%p;s=(s+p)%p;if(s)v.set(j,s);else v.delete(j)}}}return basis.size}
function peel(r){
 let fs=r.faces.map(f=>f.edges),fmap=new Map(r.faces.map((f,i)=>[f.verts.join(","),i])),count=new Map;
 for(let f of fs)for(let e of f)count.set(e,(count.get(e)??0)+1);
 let alive=new Set(fs.map((_,i)=>i)),steps=0;
 function remove(i){if(!alive.has(i))throw Error("remove");alive.delete(i);for(let e of fs[i])count.set(e,count.get(e)-1)}
 for(let cube of r.cubes){let [e,f]=cube.es;let w=[cube.x,r.rep(cube.x^(1<<e)),r.rep(cube.x^(1<<e)^(1<<f)),r.rep(cube.x^(1<<f))].sort((a,b)=>a-b);remove(fmap.get(w.join(",")))}
 for(;;){let i=[...alive].find(i=>fs[i].some(e=>count.get(e)===1));if(i===undefined)break;remove(i);steps++}
 return alive.size;
}
function unitRank(rows){rows=rows.map(x=>new Map(x));let p=0;while(rows.length){let k=rows.findIndex(row=>[...row.values()].some(x=>Math.abs(x)===1));if(k<0)break;
 let row=rows.splice(k,1)[0],i=[...row].find(x=>Math.abs(x[1])===1)[0],a=row.get(i);
 for(let v of rows){let b=v.get(i);if(!b)continue;for(let [j,x] of row){let z=(v.get(j)??0)-b*a*x;if(z)v.set(j,z);else v.delete(j)}}p++}
 if(rows.some(x=>x.size))throw Error("unresolved residual");return p;
}
for(let [n,roots] of [[3,[0]],[4,[0,4]],[5,[0,8]],[6,[0,24,144,153,270,272,280,344,404,476,954,5494]]]){
 for(let root of roots){let r=homology(n,root),rank=unitRank(r.faces.map(x=>x.row)),left=peel(r);
 if(r.h>1&&left)throw Error("strong collapse");
 console.log(n,root,r.h,r.q.length,r.edgeList.length,r.faces.length,r.nc,left,r.chords.size-rank,r.faces.length-rank-r.nc)
 }}
```

Archive lenses: [neutral topology atlas H≤19](https://github.com/eliottcassidy2000/math/blob/0a3170ab63ce5de27a8acdd1ab2b6ef81de4e953/research/tournament_neutral_atlas_H11_19_20261225.md), [tetrahedral collar parity](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/research/petersen-collar-gram-matrix-tiling-parity-vs-stretch.md), [integral projective-plane check banks](https://github.com/eliottcassidy2000/math/commit/e3ac7875b463a5324285f42021e1c2a7ea086eca). The exact 60 circle reads retain only part of the graph fundamental group; a scalar homology rank need not decide whether there is an elementary-collapse certificate. Strong versus transitive neutral topology is different even at six vertices. This does not settle any all-order neutral topology question or an absolute Hamilton count.
