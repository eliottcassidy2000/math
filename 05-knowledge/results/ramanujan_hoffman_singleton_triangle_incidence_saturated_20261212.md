# Triangle incidence removes every torsion factor from the Hoffman–Singleton three-chart glue

The three charts consist of the two 175-state parity halves and the 175 physical edges. In their tripartite graph (K), each one-step switch is joined to its single retained physical edge, giving a triangle. The 1,750 triangles so obtained partition the tripartite edges. Let (C) be the 525-by-1750 binary matrix of these triangle columns.

**The Smith form of (C) is (1^{502},0^{23})** (with surplus zero columns omitted). Thus, for an integer target on the three charts, every collection of rational linear balance conditions for expressing it as a signed sum of triangles already suffices over the integers. This is in contrast to the torsion of the tripartite adjacency or the signed pairwise transport; those are different maps.

## The balance conditions

The totals of the target on the three charts must agree (two equations). For every eigenvector (x) of the original 50-vertex graph at eigenvalue (-3), there is another equation: test against the vector whose state value is the sum of (x) over its twenty endpoints, and whose physical edge value at (uv) is (-5(x_u+x_v)).

Indeed the two matchings in a switch through (uv) together cover the 36-point root-edge grid once and (u,v) twice. The sum on the grid is (3(x_u+x_v)): the total over the physical graph is zero, while the root edge and its two neighbor wings sum to (-3(x_u+x_v)) by the eigenvector equation. The resulting triangle sum is zero. These 21 eigenvector relations are independent modulo the chart constants: if the physical edge sums are constant, summing over edges shows the constant is zero, after which connectedness and a physical odd cycle force (x=0).

The [three-chart spectral calculation](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9) gives (K) eigenvalues (20,-10,5,6,-3,0) with respective multiplicities (1,23,42,125,250,84): on a normalized triangle band of size (sigma), the signs (+) and (-) give respectively ((2sigma,-sigma,-sigma)) and ((-2sigma,sigma,sigma)), and only the band of size 5 has a negative return. As every point is in ten triangles and every tripartite edge is in exactly one, (CC^T=K+10I). Its rank is 502. That proves the 23 displayed equations exhaust the rational conditions.

## Why no extra integer condition survives

The nonzero eigenvalues of (CC^T) are (30,15,16,7,10). For a vector (z) in the saturated integer image, i.e. (zinmathbb Z^{525}capoperatorname{im}_{mathbb Q} C), the polynomial
[
F(t)=(t-30)(t-15)(t-16)(t-7)(t-10)
]
annihilates (z) when evaluated at (CC^T). Its positive-degree terms applied to (z) are all in (Cmathbb Z^{1750}), so (F(0)) kills the finite quotient of the saturated image by the integral image. Only (2,3,5,7) can divide that quotient. The replay checks the incidence has rank **502 at all four primes**, so none divides it. In particular any integer target passing the balances has a representation by signed integer triangle coefficients; no nonnegativity is asserted.

The replay follows [Hardy’s physical graph and induced matching generator](https://github.com/eliottcassidy2000/math/blob/2f86776bfe809af5a76bdf3105f702c21cadf8b3/05-knowledge/results/hardy_hoffman_singleton_boolean_vertex_eigenspace_20261212.md). Each matched state is row-labeled once, and each physical edge is row-labeled once. The exact checks certify the triangle partition and the four modular ranks.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}

const sw=M.map(([a,b])=>M.flatMap(([c,d],j)=>pc(a&c)===1&&pc(b&d)===2?[j]:[]));
const parity=Array(350).fill(-1),q=[0];parity[0]=0;for(const i of q)for(const j of sw[i])if(parity[j]<0){q.push(j);parity[j]=1-parity[i];}

const cuts=Array.from({length:350},()=>new Int8Array(175));
for(const [i,row] of S.entries())for(const e of row)cuts[i][e]=1;
const used=cuts.map(row=>new Int8Array(175)), trips=[];
for(const [a,row] of sw.entries())if(parity[a]===0)for(const b of row){
 const e=S[a].filter(e=>cuts[b][e]);
 if(e.length!==1)throw Error("nonunique");
 trips.push([a,b,350+e[0]]);used[a][e[0]]++;used[b][e[0]]++;
}
if(trips.length!==1750||cuts.some((row,i)=>row.some((b,j)=>b!==used[i][j])))throw Error("not a triangle partition");

function rank(p){
 const C=Array.from({length:525},()=>new Int32Array(trips.length));
 trips.forEach((r,j)=>r.forEach(i=>C[i][j]=1));
 let a=0;const inv=[0];
 for(let i=1;i<p;i++){let j=1;while(i*j%p!==1)j++;inv.push(j);}
 for(let c=0;c<trips.length&&a<C.length;c++){
  let b=a;while(b<C.length&&C[b][c]===0)b++;
  if(b===C.length)continue;
  [C[a],C[b]]=[C[b],C[a]];
  const R=C[a],v=inv[R[c]];
  for(let j=c;j<trips.length;j++)R[j]=v*R[j]%p;
  for(let i=a+1;i<C.length;i++){
   const V=C[i],h=V[c];if(!h)continue;
   for(let j=c;j<trips.length;j++){const x=(V[j]-h*R[j])%p;V[j]=x<0?x+p:x;}
  }
  a++;
 }
 return a;
}
const out=[2,3,5,7].map(rank);
if(out.some(r=>r!==502))throw Error("rank");
console.log(out);

```
