# The degree-six ternary #600 equations rule out five quartic orbits

In the [previous top-layer reduction](https://github.com/eliottcassidy2000/math/commit/e341142345c693761a57b4d350cccf8ef8844938), 189 of 729 leading classes survive degree eight and fall into eight reflection orbits. **Only 25 leading classes in three orbits can pass the next linearized necessary test.** Its survivors are the zero class (the lower-degree branch), one orbit of size 20, and one orbit of size four. This does not assert that any survivor lifts or settle Erdős #600.

## Test and exact certificate

Use the same degree-adapted chart. At fixed quartic representative, let a_j(x,w) be a route's quartic-representative contribution, b_j its unknown cubic contribution, c_j its unknown quadratic contribution. Lower terms of the voltage have degree at most one. Multiply the second moment by each homogeneous quadratic monomial x_i x_k, i≤k, and sum over all 81 start points x. Any omitted product has degree ≤5, so even after multiplication by x_i x_k it has degree ≤7 and sums to zero over F₃⁴. Therefore the following 300 equations hold:
```
Σ_(x,j) x_i x_k [a_j²+2a_j b_j+b_j²+2a_j c_j] = 0.
```
We keep the full expressions for these terms, so contributions of reduced degrees seven and eight need not be separated by hand. In particular this is a necessary filter regardless of the choice of high-degree representatives.

Treat the 28 quadratic-layer coordinates, the 23 cubic-layer coordinates and their 276 unordered cubic-coordinate products as formal coordinates (plus a constant column). Degree-seven equations and their products are not needed for these exclusions. If the constant row reduces to zero-free coefficient and nonzero constant, the original polynomial system is impossible. This implication only uses linear combinations of equations and multiplication by free variables; it does not assume that a feasible linearized point is a genuine voltage.

The exact ranks below use base-three *least-significant coordinate first* representatives; these are alternative representatives of the same reflection orbits, not reordered coordinates. The linearized rank is for the degree-six tests alone, including the constant column. Contradiction means that the constant column is a pivot.
```
rep      orbit size   quadratic-layer rank  linearized rank   contradiction
000000   1            0                     20               no
100000   20           8                                         24                no
001000   40           13                                       25                yes
200100   80           18                                       25                yes
110100   40           13                                       25                yes
002010   2            9                     21               yes
110201   2            9                     21               yes
112211   4            18                    20               no
```
All five exclusions already follow from these degree-six tests alone. The untested degrees at most five still contain quadratic and lower layers; the rank certificate says nothing about their eventual solvability.

## Exact replay extension

Append this block to the earlier replay, in the same JavaScript scope after its call to `console.log`. It reuses only `setup` and its ordered charts. Ranks, not floating-point solutions, certify the exclusions.
```js
{
const S4=setup(4),S3=setup(3),S2=setup(2);
const ORB=[{"root":[0,0,0,0,0,0]},{"root":[1,0,0,0,0,0]},{"root":[0,0,1,0,0,0]},{"root":[2,0,0,1,0,0]},{"root":[1,1,0,1,0,0]},{"root":[0,0,2,0,1,0]},{"root":[1,1,0,2,0,1]},{"root":[1,1,2,2,1,1]}];
const mod=x=>(x%3+3)%3, B=S4.tables,C=S3.tables,D=S2.tables;
const els=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3));
const ms=[[0,0]]; for(let i=0;i<4;i++)for(let j=i;j<4;j++)ms.push([i,j]);
const W=ms.map((p,i)=>els.map(x=>i?x[p[0]]*x[p[1]]%3:1));
const pairs=[];for(let i=0;i<23;i++)for(let j=i;j<23;j++)pairs.push([i,j]);
const dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0));
const choices=ORB.map(o=>o.root);
const place=Array.from({length:28+23+pairs.length+1},(_,i)=>1n<<BigInt(i));
const add=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
const pivot=()=>{const p=new Map;return {p,push:r=>{while(r[0]||r[1]){const n=r[0]|r[1],k=n&-n;if(r[1]&k)r=[r[1],r[0]];const v=p.get(k);if(v)r=add(r,[v[1],v[0]]);else {p.set(k,r);return;}}}}};
const symbolic=[];
for(let d=0;d<30;d++)for(let m=1;m<11;m++){
 const c=Array(pairs.length).fill(0);
 for(let x=0;x<81;x++){const w=W[m][x];if(!w)continue;for(const v of C[d][x])for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];c[k]+=w*v[i]*v[j]*(i===j?1:2);}}
 symbolic.push(c.map(mod));
}
function encode(row,offset=0){let p=0n,q=0n;for(let j=0;j<row.length;j++){if(mod(row[j])===1)p|=place[j+offset];if(mod(row[j])===2)q|=place[j+offset];}return [p,q];}
const output=choices.map(v=>{
 const R=pivot();let wr=0;
 for(let d=0;d<30;d++){
  for(let m=1;m<11;m++){
   const c=Array(28+23).fill(0);let h=0;
   for(let x=0;x<81;x++){const w=W[m][x];if(!w)continue;for(let j=0;j<6;j++){
    const a=dot(v,B[d][x][j]);if(!a)continue;h+=w*a*a;const dd=D[d][x][j],cc=C[d][x][j];for(let k=0;k<28;k++)c[k]+=2*w*a*dd[k];for(let k=0;k<23;k++)c[28+k]+=2*w*a*cc[k];
   }}
   R.push(encode([...c,...symbolic[wr++],h]));
  }
 }
 const ann=place[28]-1n;
 return {v:v.join(""),rank:R.p.size,cRank:[...R.p.keys()].filter(k=>k&ann).length,contradiction:R.p.has(place.at(-1))};
});
console.log(output);
}
```
