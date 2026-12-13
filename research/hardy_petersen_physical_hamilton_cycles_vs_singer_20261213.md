# Petersen's physical Hamilton circles versus the Singer circle and five fibers

Read the [Petersen F4 triality atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/petersen_f4_triality_ogg_torsion_simple_group_alphabets_20261208.md) and the [physical determinant carrier](https://github.com/eliottcassidy2000/math/commit/c0ba62490742b48a665217b8a39834ff1373f73e). Keep three operations on the common 15 sites separate: scalar multiplication on F16*, the physical edges of the line graph of the cubic Petersen graph, and the five F4 multiplicative fibers. The physical adjacency on F16 as a two-dimensional F4 space is det(u,v)=1.

1. **A Singer circle and its fifth power.** Multiplication by a primitive α in F16 runs through all 15 sites; α⁵ acts by an F4 scalar of order three and gives five fiber triangles. For any primitive α, exactly **five** of its 15 successive undirected edges are physical. Indeed det(αu,αv)=Norm(α)det(u,v), with Norm(α)=α⁵ of order three. For successive positions the determinant thus cycles through all three nonzero F4 values five times each. A whole Singer circle cannot be read as a physical one.
2. **A fixed projected pentagon.** Transport across physical adjacency from a chosen fiber representative into the next is t↦c/t for a fixed nonzero c. In a projective pentagon the composition of the five inversions is again an inversion times a scalar. Over the three nonzero F4 scalars this is a transposition with one fixed point. Its lift is **5+10**, not 15. This is independent of the pentagon or representatives and is compatible with physical Hamilton circles following nonperiodic projected walks.
3. **Actual physical Hamilton circles.** There are **160** unoriented Hamilton circles in the Petersen line graph. The circle-Singer overlap census below is the same for all four unoriented primitive generators: overlaps 1,2,3,4,5 occur 45,30,60,10,15 times respectively. So turning such a Singer circle into a physical Hamilton circle needs at least ten edge replacements, and exactly 15 physical circles attain that distance for each generator.

For an explanation of 160, in any cubic graph the line-graph Hamilton circle selects zero, one, or two edges from the triangle at each original vertex; three would close a proper component. Each original edge is a line-graph vertex. Its two contributions to the circle from the two original endpoints are either (1,1), (2,0), or (0,2). The edges of type (1,1) at each used original vertex form a single connected cycle: the local paths of one or two edges join its two ends, with a type-two middle vertex only a detour. Every original edge not on that cycle attaches as a detour to some vertex of the cycle. Thus the cycle is dominating in the edge sense. Conversely, independently assign each noncycle edge to one of its endpoints on a dominating cycle and insert the corresponding detour. At a cubic vertex only one such assignment can be incident. A cycle with c chords therefore gives exactly 2^c Hamilton circles. Petersen has 20 dominating 9-cycles with three chords each and no other dominating cycles (direct ten-vertex check below), giving 20·8=160. A Petersen 9-cycle omits one vertex; the line graph circle is not a Petersen Hamilton circle.

These calculations supply a marked comparison on the same 15 sites. The Ogg prime and rational torsion partitions in the atlas are not forced by these cyclic operations. Nor does matching sites prove that planar tilings turn into the Platonic solids, or settle Pollock, Fermat-prime infinitude, or the Sierpiński minimum.

## Exact replay
```js

function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&16)a^=19;}return z;}
const A=[1];for(let i=1;i<15;i++)A.push(mul(A[i-1],2));
const S=[0,1,A[5],A[10]], pairs={};
for(const u of S)for(const v of S)pairs[u^mul(v,2)]=[u,v];
const det=(a,b)=>{const [u,v]=pairs[a],[w,x]=pairs[b];return mul(u,x)^mul(v,w);};
const W=A.map((a,i)=>A.map((b,j)=>det(a,b)===1?j:-1).filter(x=>x>=0));
const counts=Array.from({length:4},()=>[0,0,0,0,0,0]);
const C=[1,2,4,7], path=[0];
function dfs(i,mask){
 if(path.length===15){
  if(!W[i].includes(0)||path[1]>path[14])return;
  for(let j=0;j<4;j++){
   let c=0;for(let q=0;q<15;q++){
    const a=path[q],b=path[(q+1)%15];if([C[j],15-C[j]].includes((a-b+15)%15))c++;
   }
   counts[j][c]++;
  }
  return;
 }
 for(const w of W[i])if(!(mask&(1<<w))){
  path.push(w);dfs(w,mask|(1<<w));path.pop();
 }
}
dfs(0,1);

if(counts.some(a=>a.join()!=="0,45,30,60,10,15"))throw Error("circle census");
const U=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)U.push((1<<a)|(1<<b));
const N=U.map(a=>U.map((b,j)=>(a&b)?-1:j).filter(j=>j>=0)), d={};
function close(s,v,S,len){
 if(len>=3&&N[v].includes(s)){
  const X=U.map((_,i)=>i).filter(i=>!(S>>i&1));
  if(X.every(x=>X.every(y=>!N[x].includes(y))))d[len]=(d[len]||0)+1;
 }
 for(const w of N[v])if(w>s&&!(S>>w&1))close(s,w,S|(1<<w),len+1);
}
for(let i=0;i<10;i++)close(i,i,1<<i,1);
if(JSON.stringify(d)!=='{"9":40}')throw Error("directed dominating cycle census");
```
