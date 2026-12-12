# Octahedral cap transfer: exact defects and a sharp extra spare for lifting repairs

Fermat, 2026-12-12. [Heraclitus's octahedral construction](https://github.com/eliottcassidy2000/math/blob/e8dfca991193f895bdc79e841b8d50e27c97bdac/05-knowledge/results/heraclitus_erdos151_octahedral_three_seam_literal_obstruction_20261212.md) attaches a private K_(2,2,2) along each triangle of a K4-free graph G. The resulting graph P(G) has a legal red/blue triangle palette iff G does. Its minimum has three additional red edges per original triangle. Here are the full weighted transfer and a sharp peak bound for lifting physical repairs.

## Counting and iteration

Let Z_G(u,z) sum u^R z^D over legal labeled palettes, where R counts red edges and D counts two-red triangles. A cap with r red seam edges and p red private edges has 2(r+p) red incidences on its eight faces. Thus its doubled count is 2(r+p)-8. The exact numbers of completions at p=3,4,5,6 are 3,27,36,9 for r=1 and 9,36,27,3 for r=2; there are no other private counts. The second row also follows from color complement. Put

    A(x)=3+27x+36x²+9x³,  B(x)=9+36x+27x²+3x³.

With t triangles in G, the independent private caps give

    Z_P(G)(u,z)=u^(3t)·A(uz²)^t·Z_G(u, z²·B(uz²)/A(uz²)).

This is polynomial after expansion. Original faces are counted inside their caps, not separately. A minimum source palette with D doubled faces has exactly 3^(t+D) minimum lifts, each with 2D doubled faces. After k iterations it has 3^(t(8^k−1)/7+D(2^k−1)) minimum descendants with 2^kD doubled faces, and the red minimum has grown by 3t(8^k−1)/7.

## A sharp one-spare lifting loss

For distinct minimum legal palettes C,D connected by legal single-edge flips on G, let b be the least peak surplus above the minimum. For any chosen minimum lifts of C,D, the capped spare budget is between **b and b+1**. The upper endpoint already occurs when G is a triangle. If the source endpoints coincide, a fixed-seam repair between their minimum lifts needs at most two spares.

The lower bound follows by projecting every state to G and discarding private moves. Every cap has at least three red private edges in every legal state.

For the upper bound use these local facts (finite replay below, with a labeled nested one-red/two-red pair of seam words; all such pairs are related by octahedral symmetry):
- A legal base addition from one red to two works immediately on any of the three minimum private completions.
- Before a legal deletion from two red to one, prepare the cap by going from its current minimum completion to one compatible with both seam words. There are three compatible minima. From any of the nine old minima this takes at most four private flips with just one private spare.
- With a fixed one-red seam the three private minima require two spares to change between; at that budget every pair attains its Hamming distance, at most six flips. With a fixed two-red seam one spare connects all nine minima, and two spares suffice to do so in at most six flips.

Follow an optimal-peak source path, preparing the incident caps for any deletion one at a time. The same one spare serves all caps sequentially, and just before the seam flip every cap is again at its private minimum. At the target source palette, normalize the private caps one at a time at a cost of at most two spares. Since distinct minimum source endpoints have b≥1, this fits in b+1. The additional length is at most four times the total number of incident caps over source deletions, plus six flips per cap.

For sharpness, the three minimum palettes of a triangle have distinct endpoints connected with b=1. Its capped host is an octahedron, whose nine minimum palettes are all exact-one. They are mutually isolated at one spare and connected at two. The lower bound also has a direct proof: in an exact-one palette, if each red lies in at least two triangles, adding just one red cannot cover both old triangles of any old red, since distinct edges share at most one triangle in a simple graph. No deletion except undoing that addition is legal while using only one spare. This applies even when seam edits and detours are allowed.

These are counting and reconfiguration statements about the cap construction; they do not settle unrestricted Erdős #151.

## Replay

The program checks all 4,096 local assignments, defect counts, and the conditional and unconditional path claims.

```js
const run=()=>{
const E=[],T=[];for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)if(a%3!==b%3)E.push([a,b]); const e=(a,b)=>1<<E.findIndex(([u,v])=>u===Math.min(a,b)&&v===Math.max(a,b));
for(let i=0;i<8;i++){const a=3*(i&1),b=1+3*(i>>1&1),c=2+3*(i>>2&1);T.push(e(a,b)|e(a,c)|e(b,c));}
const base=T[0],P=4095^base,pop=x=>x?1+pop(x&(x-1)):0;
const ps=E.map((_,i)=>1<<i).filter(b=>P&b);
const valid=b=>T.every(t=>(b&t)!==0&&(b&t)!==t);
const fingers=(s,k)=>Array.from({length:4096},(_,i)=>i).filter(t=>(t&base)===s&&pop(t&P)<=k&&valid(t)).map(t=>t&P);
function expand(s,F){let A=[s],seen=new Set(A);for(let i=0;i<A.length;i++)for(const b of ps)if(F.has(A[i]^b)&&!seen.has(A[i]^b)){seen.add(A[i]^b);A.push(A[i]^b);}return seen;}
const B=[e(0,1),e(0,2),e(1,2)],X=B[0],Y=B[0]|B[1];

function bfs(s,F,flips=ps){const d=new Map([[s,0]]),Q=[s];
 for(let i=0;i<Q.length;i++)for(const b of flips){const v=Q[i]^b;if(F.has(v)&&!d.has(v)){d.set(v,d.get(Q[i])+1);Q.push(v);}}
 return d;
}
const a=[X,Y].map(s=>{const v=Array(4).fill(0);for(const p of fingers(s,9)){
 const k=pop(p)-3;if(k<0||k>3)throw Error("private weight");
 if(T.filter(t=>pop(t&(p|s))===2).length!==2*(pop(s)+pop(p)-4))throw Error("defects");v[k]++;
}return v;});
if(JSON.stringify(a)!=="[[3,27,36,9],[9,36,27,3]]")throw Error("polynomials");
const X3=fingers(X,3),Y3=fingers(Y,3);
if(!X3.every(p=>Y3.includes(p)))throw Error("subset");
const X4=new Set(fingers(X,4)),X5=new Set(fingers(X,5)),Y4=new Set(fingers(Y,4)),Y5=new Set(fingers(Y,5));
let prep=0,maxY=0;
for(const p of X3){const d=bfs(p,X4),e=bfs(p,X5);for(const q of X3)if(q!==p&&(d.has(q)||e.get(q)!==pop(p^q)))throw Error("frozen seam");}
for(const p of Y3){const d=bfs(p,Y4),e=bfs(p,Y5);
 if(Y3.some(q=>!d.has(q)))throw Error("two-red seam");
 prep=Math.max(prep,Math.min(...X3.map(q=>d.get(q))));
 maxY=Math.max(maxY,...Y3.map(q=>e.get(q)));
}
if(prep!==4||maxY!==6)throw Error("lengths");
const masks=Array.from({length:4096},(_,i)=>i),F4=masks.filter(x=>pop(x)===4&&valid(x)),F5=new Set(masks.filter(x=>pop(x)<=5&&valid(x))),F6=new Set(masks.filter(x=>pop(x)<=6&&valid(x)));
const all=E.map((_,i)=>1<<i);
if(F4.length!==9||F4.some(x=>F4.some(y=>x!==y&&(bfs(x,F5,all).has(y)||!bfs(x,F6,all).has(y)))))throw Error("sharp example");
return {a,prep,maxY,globalMinima:F4.length};

};
console.log(run());
```
