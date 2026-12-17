# A power-bank contrast beyond the maximal-order filters

The [S₁₁ hidden-order contrast](https://github.com/eliottcassidy2000/math/blob/29a8b416eb01252039610a1a094883f2e83276ba/research/erh-full-power-bank-order-rank-and-s11-contrast.md) is a scalar eigenfilter supported on two maximal order parts. A different phenomenon first occurs in **S₂₉**: a power-bank null direction with necessary terms at **nonmaximal** order parts. Write m for a permutation's order and take
```
f(m) = −6400·1_(40|m) + 11200·1_(50|m) + 15103·1_(100|m).
```
Then E[f(ord(g^d))]=0 for every d≥1, yet f is not in the span of the zero-mean maximal-part scalar filters. In particular f(40) is nonzero but f(20)=0, whereas f(80)=f(40) is nonzero and squaring an order-80 element retains that value. Squaring therefore does not act by any one scalar on f. This concerns trivial density terms, not actual Hecke zero patterns.

## The six-address block

For fixed prime support R, exactly the realized positive valuation vectors occur in the shifted-tail matrix of the cited theorem. In S₂₉ and R={2,5}, order parts label its six columns as
```
10, 20, 40, 80, 50, 100.
```
The maximal parts are 80 and 100, so scalar filters give only one zero-mean direction in this support. The joint tail matrix, divided by the common gcd of its entries, is
```
21792573485 12751058624 4413747200 1146880000 1638400000 655360000
12751058624  4413747200 1146880000          0  655360000         0
 4413747200  1146880000          0          0          0         0
 1146880000           0          0          0          0         0
 1638400000   655360000          0          0          0         0
  655360000           0          0          0          0         0
```
The first four rows have rank four by their nonzero opposite diagonal; the last two lie in the span of rows three and four. Thus the block has nullity two. Multiplying by (0,0,−6400,0,11200,15103) kills every row. In the original order chart, a column is the indicator that its threshold divides the order, so this vector gives the stated f. Expanding by supports is a direct basis decomposition: no linear combination of maximal-part filters in other supports can supply its nonmaximal terms in this one. An independent direct tally over the 7,680 divisor powers of the exponent of S₂₉ also gives zero for every row.

## First occurrence and reproducible check

For each support with b distinct componentwise maxima, at least b−1 kernel dimensions come from maximal-part scalar filters. In Sₙ for all n≤28 that accounts for the **entire** kernel. At n=29 the full order-bank nullity is 11 on 187 orders, while these scalar filters account for 10. The {2,5} block above supplies the extra one. At n=30 its shape still gives the same extra null dimension. These statements come from the following exact calculation: enumerate cycle partitions with their integer multiplicities, group thresholds by support, form the matrix indexed by m and n with coefficient equal to the number of permutations whose order is divisible by mn/rad(m), and use fraction-free elimination. A unique maximal threshold gives a triangular block, so the replay skips it.

```js
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
const lcm=(a,b)=>a/g(a,b)*b;
function allWeights(n){
 const fac=[1n];for(let i=1;i<=n;i++)fac.push(fac.at(-1)*BigInt(i));
 const cnt=Array(n+1).fill(0),W=new Map;
 function dfs(r,i,m){if(r===0){let d=1n;for(let j=1;j<=n;j++)if(cnt[j])d*=BigInt(j)**BigInt(cnt[j])*fac[cnt[j]];W.set(m,(W.get(m)??0n)+fac[n]/d);return;}
 for(let j=i;j<=r;j++){cnt[j]++;dfs(r-j,j,lcm(m,BigInt(j)));cnt[j]--;}}
 dfs(n,1,1n);return W;
}
function fac(a){let u=[];for(let p=2n;p*p<=a;p++)if(a%p===0n){let e=0;while(a%p===0n){e++;a/=p;}u.push([p,e]);}if(a>1n)u.push([a,1]);return u;}
function gauss(B){let i=0,C=[];for(let j=0;j<B[0].length&&i<B.length;j++){
 let z=B.findIndex((r,k)=>k>=i&&r[j]!==0n);if(z<0)continue;
 [B[i],B[z]]=[B[z],B[i]];C.push(j);
 for(let k=i+1;k<B.length;k++)if(B[k][j]){const a=B[i][j],b=B[k][j],d=g(a,b);let Y=B[k].map((v,h)=>v*(a/d)-B[i][h]*(b/d));const f=Y.reduce(g,0n);if(f)Y=Y.map(v=>v/f);B[k]=Y;}
 i++;}return {i,C,B};}
function blocks(n,W){
 const B=new Map,F=new Map;
 for(const [m] of W){let A=fac(m),s=A.map(x=>x[0]).join();if(!B.has(s))B.set(s,[]);B.get(s).push([m,A.map(x=>x[1])]);F.set(m,A);}
 const R=[];
 for(const [s,A] of B){if(A.length===1)continue;const p=s.split(",").map(BigInt);
  const mapped=new Map(A.map(([m])=>[String(m),m]));const maxima=A.filter(([m])=>!A.some(([a])=>a!==m&&a%m===0n));
  if(maxima.length===1)continue;
  const base=p.reduce((a,b)=>a*b),N=A.map(([m])=>[...W].reduce((s,[v,w])=>v%m===0n?s+w:s,0n)),byM=new Map(A.map(([m],i)=>[m,N[i]]));
  const M=A.map(([m])=>A.map(([a])=>byM.get(a*m/base)??0n));const T=gauss(M.map(v=>v.slice()));
  R.push({s,A:A.map(x=>String(x[0])),maxima:maxima.map(x=>String(x[0])),d:A.length-T.i,M,T});}
 return R;
}

for(let n=1;n<=30;n++){
 const W=allWeights(n),Z=blocks(n,W);
 const extra=Z.reduce((s,r)=>s+r.d-(r.maxima.length-1),0);
 if(extra!==(n>=29?1:0))throw Error([n,extra]);
 if(n===29){
   const z=Z.find(r=>r.s==="2,5"), f=[0n,0n,-6400n,0n,11200n,15103n];
   if(W.size!==187||Z.reduce((s,r)=>s+r.d,0)!==11||z.d!==2||
     z.M.some(row=>row.reduce((s,x,i)=>s+x*f[i],0n)!==0n))throw Error("witness");
 }
}
```
