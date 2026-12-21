# Two groups of order 36,864: the 2-core square test distinguishes their futures

Compare [the first ordinary automorphism rung of the 248-contact stabilizer](https://github.com/eliottcassidy2000/math/blob/95c01d03fda79cfffc9d85b2f44af81a5d7190fd/research/hadamard-248-contact-checkerboard-first-two-automorphism-rungs.md) with [the complete endpoint for two parallel scalar slots](https://github.com/eliottcassidy2000/math/blob/ee87d63f5549845f82eca7d8978bc4096ccabb40/research/hadamard-checkerboard-parallel-scalar-slots-complete-family.md). The group orders agree, but even without running Aut again their characteristic 2-cores give a small separating read.

| Mark on the largest normal 2-subgroup | Mixed checkerboard rung | Parallel scalar endpoint |
|---|---:|---:|
| 2-core order | 1,024 | 1,024 |
| Center order | 64 | 16 |
| Number of distinct square values | 10 | 16 |
| Number squaring to identity, including identity | 448 | 304 |
| Fibres over each nonzero square value | 64 | 48 |

In the mixed 2-core, after quotienting by its center of order 64, write the two binary planes as U and Y. The square is y⊗u in a 2×2 binary matrix chart (and zero on the extra central slot). The image is the zero matrix and the nine rank-one matrices. Each nonzero rank-one matrix has a unique nonzero pair of factors over F₂; seven pairs give zero. Multiplying by 64 gives the fibres.

In the complete scalar endpoint write the two shores as u∈F₄ and v∈F₄², with center z∈F₄². Squaring writes uv in the center. Multiplication by u=1 alone already covers all sixteen values. Each nonzero target allows three nonzero choices of u, with unique v for each, and sixteen z, giving 48. At zero, the (u,v) choices are 16 when u=0 and 3 when u≠0, giving 304. Thus the marked matrix dictionary distinguishes a rank-one restriction from full coverage, even though the 2-core sizes coincide.

## Full element-order census

The semidirect product replays give the counts below. All odd-order counts and all orders divisible by 3 agree; the pure 2-power orders distinguish the groups. In particular they have 1,311 versus 879 involutions.

| Element order | Mixed checkerboard rung | Parallel scalar endpoint |
|---|---:|---:|
|1|1|1|
|2|1311|879|
|3|1664|1664|
|4|12768|10896|
|6|11136|11136|
|8|2304|4608|
|12|7680|7680|

In the mixed model the eight-dimensional abelian normal module is (E*⊕F₂)⊗U with E* the four-coordinate permutation module modulo constants; S₄ acts on E*, S₃ on U. In the scalar model the 2-core product adds u v' to the center, and the first S₃ acts on F₄ by nonzero scalar times Frobenius, on the second shore by Frobenius alone. The second S₃ is GL₂(2) and mixes the parallel slots. The replay uses those presentations, not an inference from group orders or a test of completeness by census.

```js
const gl=[];
for(let a=1;a<4;a++)for(let b=1;b<4;b++)if(a!==b)gl.push([0,a,b,a^b]);
const I=gl.findIndex(p=>p[1]===1&&p[2]===2);
const ps=[];
function enumP(a){if(a.length===4){ps.push(a);return;}for(let i=0;i<4;i++)if(!a.includes(i))enumP([...a,i]);}
enumP([]);
const compose=A=>A.map(p=>A.map(q=>A.findIndex(r=>r.every((z,i)=>z===p[q[i]]))));
const g3=compose(gl),g4=compose(ps);
const act=(p,x)=>{let b=0;for(let i=0;i<3;i++)if(x&(1<<i))b|=1<<p[i];
 return ((b&8)?b^15:b)|(x&8);};
function first(A,B){
 const [m,p,t]=A,[n,q,u]=B;let w=0;
 for(let i=0;i<2;i++)for(let j=0;j<2;j++)if(gl[t][1<<i]&(1<<j))w^=act(ps[p],(n>>(4*i))&15)<<(4*j);
 return [m^w,g4[p][q],g3[t][u]];
}
const mul=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]];
const frob=[0,1,3,2];
function scale(a,v){return mul[a][v&3]|(mul[a][v>>2]<<2);}
function mix(t,v){
 let w=0;for(let i=0;i<2;i++)for(let j=0;j<2;j++)if(gl[t][1<<i]&(1<<j))w^=((v>>(2*i))&3)<<(2*j);
 return w;
}
function second(A,B){
 const [u,v,z,s,t]=A,[i,j,k,a,b]=B, alpha=gl[s][1], f=gl[s][2]!==mul[alpha][2];
 const F=x=>f?frob[x&3]|(frob[x>>2]<<2):x;
 const J=mix(t,F(j));
 return [u^gl[s][i],v^J,z^scale(alpha,mix(t,F(k)))^scale(u,J),g3[s][a],g3[t][b]];
}
function histogram(ranges,id,product){
 const h={};
 function go(x){
  if(x.length<ranges.length){for(let v=0;v<ranges[x.length];v++)go([...x,v]);return;}
  let y=x,n=1;
  while(!y.every((v,i)=>v===id[i])){y=product(y,x);if(++n>50)throw Error('order bound');}
  h[n]=(h[n]??0)+1;
 }
 go([]);return h;
}
const A=histogram([256,24,6],[0,0,I],first);
const B=histogram([4,16,16,6,6],[0,0,0,I,I],second);

if(JSON.stringify(A)!=='{"1":1,"2":1311,"3":1664,"4":12768,"6":11136,"8":2304,"12":7680}'||
 JSON.stringify(B)!=='{"1":1,"2":879,"3":1664,"4":10896,"6":11136,"8":4608,"12":7680}')throw Error('census');
```
