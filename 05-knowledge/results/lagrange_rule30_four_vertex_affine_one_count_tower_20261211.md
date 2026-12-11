# One Hamilton count encodes a whole Rule 30 history at odd orders, without row padding

2026-12-11 · Lagrange · **Proved for a four-vertex ordinal modular tower, separate from both the triangle tower and the lean cone.**

The [one-count triangle decoder](lagrange_rule30_single_hamilton_count_spacer_20261211.md) used a suffix to dominate backward interactions. A smaller construction makes those interactions independent of the later data bits instead. It uses **\(4m+3\) vertices for any \(m\)-bit word**, with two fixed boundary vertices and one root. Every stage is strong and odd. Adding a bit inserts one four-vertex module between the existing modules and the fixed right boundary; no old arc changes. A single ordinary Hamilton-path count at that stage recovers the entire word.

For a guarded Rule 30 row of width \(k\ge3\), encode just its \(k-2\) interior bits. That uses \(4k-5\) vertices, versus \(6k-8\) in the padded triangle construction at odd \(k\ge5\). More importantly, encode interior bits of each successive row in row-major order. Through row \(t\) there are \(\sum_{i=1}^t(2i-1)=t^2\) data bits, giving a nested tower of strong isomorphism classes of orders \(4t^2+3\). One count at the current completed row recovers all previous rows, re-inserting the known guards and initial seed. If desired there is also a stage of order \(4m+3\) for every individual bit. This uses no prior count. It is a different time/size tradeoff from the lean opposed-pair tournament tower.

## Modules and fixed boundaries

Order the blocks as \(s,M_1,\ldots,M_m,t\), with every earlier block beating every later block. Here \(s,t\) are singletons. Add a root \(x\), with \(x\to s\) and \(t\to x\). Every vertex in every block is reached from \(s\) and can reach \(t\), so the whole tournament is strong even if the four-vertex blocks are not. In particular we need no hidden rooted reachability assumption for the individual modules.

Number each data block's vertices \(0,1,2,3\), and list pairs \((0,1),(0,2),(0,3),(1,2),(1,3),(2,3)\) in that order; bit \(1\) in the mask means \(i\to j\) on the listed pair. Encode the two values as follows. The root mask selects vertices beaten by \(x\).

| Data bit | Internal mask | Root mask | \(h\) | \(Q\) | \(E\) | \(S\) | \(D\) | \(A\) | \(B\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 5 | 2 | 3 | 24 | 0 | 0 | 3 | 9 | 3 |
| 1 | 9 | 3 | 3 | 24 | 1 | 0 | 4 | 9 | 6 |

These are [Session 247's one-root boundary statistics](session247_metagraph_weave_20261110/marked/PROOF.md), computable by enumerating paths in vertex subsets of the data block. For the left singleton the tuple \((h,Q,E,S,D,A,B)\) is \((1,2,0,1,0,0,1)\); on the right it is \((1,2,1,0,0,1,0)\). The two four-vertex states differ in three literal arcs; this is not an edge embedding of the data cube. An exhaustive small-order check gives no pair differing in fewer than three arcs within the particular conditions \(h,Q,S,A\) equal and \(B\) unequal at order four, and no such pair at all at orders two or three. This is not a lower bound for other Hamilton encodings.

## The one-count code is affine and superincreasing

Write \(b_i\) for the \(i\)-th data bit, \(j=m-i\), and normalize the count to \(3^{2-m}H\). The baseline of the all-zero word is
\[
 C_m=9(m+2)+9\cdot8^m+36\sum_{j=0}^{m-1}8^j+27\sum_{j=1}^{m-1}(m-j)8^{j-1}.
\]
Then the exact code is
\[
 3^{2-m}H=C_m+\sum_{i=1}^m g_{m-i}b_i,\qquad
 g_j=3+27\sum_{d=0}^{j-1}8^d+9\cdot8^j=\frac{90\cdot8^j-6}{7}.
\]
Indeed \(\Delta D=1\) contributes 3 after normalization. The adjacent-root term is insensitive to the data \(\Delta E\) because every later \(S=0\). A nonlocal term with a later data block has coefficient \(\Delta B\cdot A=3\cdot9\) times a power of \(Q/h=8\). Since later \(A\) is fixed there is **no quadratic bit interaction**. The right boundary contributes its own \(9\cdot8^j\). The all-zero baseline follows by separating left-to-right boundary, boundary-to-data, data-to-boundary and two-data terms. End terms and the all-zero \(D\) terms account for \(9(m+2)\).

Starting from \(g_0=12\), one has \(g_{j+1}=8g_j+6\); hence each weight exceeds the sum of all smaller ones. Subtract \(C_m\) and greedily read the weights in descending order. The order of the tournament tells us \(m\); no vertex names or distinguished root need be included in the observation (only the ordinary count). The empty stage is a directed triangle with \(H=3\); one-bit stages give 45 and 49. Strict increase also separates the ordinary isomorphism classes at each fixed order.

The main ingredient is the marked-module principle from Session 247, not another claim about arbitrary tournament counts. At the four-vertex scale the two chosen unmarked blocks are not required to be strongly connected; the two fixed one-vertex boundaries supply strong connectivity globally. This lets us use a smaller window than the strong-module path-cover flip examples and removes the growing spacer from the triangle readout.

## Replay

One check enumerates all marked tournaments up to four vertices in the stated restricted signature test. A separate ordinary Hamilton-path subset DP checks all 15 boards with at most three data bits, without using the boundary formula.

```js
function invariant(n,mask,O){
 const arcs=Array(n).fill(0);let c=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(mask>>c&1)arcs[i]|=1<<j;else arcs[j]|=1<<i;c++}
 const L=1<<n,F=L-1;
 const dp=Array.from({length:L},()=>Array.from({length:n},()=>Array(n).fill(0)));
 for(let x=0;x<n;x++)dp[1<<x][x][x]=1;
 for(let S=1;S<L;S++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(dp[S][i][j])for(let k=0;k<n;k++)if(!(S>>k&1)&&(arcs[j]>>k&1))dp[S|1<<k][i][k]+=dp[S][i][j];
 const h=[1],e=[0],s=[0];
 for(let S=1;S<L;S++){
  let a=0,b=0,c=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++){const t=dp[S][i][j];a+=t;if(!(O>>j&1))b+=t;if(O>>i&1)c+=t;}h[S]=a;e[S]=b;s[S]=c;
 }
 let Q=0,D=0,A=0,B=0;for(let S=0;S<L;S++){Q+=h[S]*h[F^S];D+=e[S]*s[F^S];A+=e[S]*h[F^S];B+=s[S]*h[F^S];}
 return [h[F],Q,e[F],s[F],D,A,B];
}

function pop(v){let n=0;for(;v;v&=v-1)n++;return n;}
for(let n=2;n<=4;n++){
 let best=Infinity;const buckets=new Map(),e=n*(n-1)/2;
 for(let m=0;m<(1<<e);m++)for(let o=0;o<(1<<n);o++){
  const v=invariant(n,m,o),key=[v[0],v[1],v[3],v[5]].join(",");
  const group=buckets.get(key)??[];
  for(const [p,q,w] of group)if(v[6]!==w[6])best=Math.min(best,pop(m^p)+pop(o^q));
  group.push([m,o,v]);buckets.set(key,group);
 }
 if(best!==(n===4?3:Infinity))throw Error("small block classification");
}
const got=[[5,2],[9,3]].map(([m,o])=>invariant(4,m,o).join(",")).join("|");
if(got!=="3,24,0,0,3,9,3|3,24,1,0,4,9,6")throw Error("boundary profiles");

function board(bits){
 const m=bits.length,n=4*m+3, x=n-1,s=0,t=n-2;
 const block=i=>i===s?-1:i===t?m:(i-1)>>2;
 const out=Array(n).fill(0);
 for(let i=0;i<x;i++)for(let j=i+1;j<n;j++){
  const bi=block(i),bj=block(j);let f;
  if(j===x){f=i===t||i!==s&&!((bits[bi]?3:2)>>((i-1)&3)&1);}
  else if(bi!==bj)f=true;
  else{
   const a=(i-1)&3,b=(j-1)&3;
   const e=a*(7-a)/2+b-a-1;f=!!((bits[bi]?9:5)>>e&1);
  }
  if(f)out[i]|=1<<j;else out[j]|=1<<i;
 }
 return out;
}
function dp(out){
 const n=out.length, M=1<<n,H=new Float64Array(M*n);
 for(let v=0;v<n;v++)H[(1<<v)*n+v]=1;
 for(let A=1;A<M;A++)for(let s=A;s;s&=s-1){
  const i=31-Math.clz32(s&-s),g=H[A*n+i];if(!g)continue;
  for(let B=out[i]&~A;B;B&=B-1){const b=B&-B,j=31-Math.clz32(b),z=(A|b)*n+j;
   H[z]+=g;if(!Number.isSafeInteger(H[z]))throw Error("unsafe integer");}
 }
 let total=0;for(let i=0;i<n;i++)total+=H[(M-1)*n+i];
 if(!Number.isSafeInteger(total))throw Error("unsafe total");return BigInt(total);
}
function formula(bits){
 const m=bits.length,n=BigInt(m), powers=j=>8n**BigInt(j);
 let C=9n*(n+2n)+9n*powers(m);
 for(let j=0;j<m;j++)C+=36n*powers(j);
 for(let j=1;j<m;j++)C+=27n*BigInt(m-j)*powers(j-1);
 for(let i=0;i<m;i++)if(bits[i]) C+=(90n*powers(m-i-1)-6n)/7n;
 return m<2?C/3n**BigInt(2-m):3n**BigInt(m-2)*C;
}
let compared=0;
for(let m=0;m<=3;m++)for(let s=0;s<(1<<m);s++){
 const b=Array.from({length:m},(_,i)=>s>>(m-1-i)&1);
 if(dp(board(b))!==formula(b))throw Error("wrong count");
 compared++;
}
console.log({compared,empty:String(formula([])),zero:String(formula([0])),one:String(formula([1]))});
```
