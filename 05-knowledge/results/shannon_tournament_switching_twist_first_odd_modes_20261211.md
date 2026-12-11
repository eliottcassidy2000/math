# The first twisted odd modes are polygons and figure-eights

In the [ordinary and sign-twisted cut-switching metagraphs](https://github.com/eliottcassidy2000/math/commit/6924854bb620c2f077e17c71d64b6946c5452554), use the weighted arc-flip operator, whose Walsh degree j corresponds to eigenvalue 1-2j/binom(n,2). The exact answer below concerns the odd part of the signed relabel action, not simple unweighted adjacency.

Let A(j) count partitions of j into distinct integers at least 3 congruent to 3 mod 4. Let B(j) count the ways to choose an unordered pair of lobe lengths and such a partition of the remaining weight so that the total is j. Lobe lengths are at least 3 and congruent to 2 or 3 mod 4, and an equal lobe pair is allowed only in the odd case. In B(j), the independent polygon partition may reuse a lobe length, since those are not isomorphic connected components.

- Every odd degree j<=n-2 has zero twisted multiplicity.
- For even n, twisted degree n-1 has multiplicity A(n-1).
- For odd n, twisted degree n has multiplicity A(n)+B(n).

At n=9, the two first modes are a 3-and-3 figure-eight plus a separate triangle, and a 3-and-6 figure-eight. At even n divisible by 4, degree n-1 always occurs (one polygon). At even n=2 mod 4 it occurs iff n>=22, since the first relevant partition has parts 3,7,11. At odd n>=7, degree n always occurs: a single polygon if n=3 mod 4, and the lobes 3,n-3 if n=1 mod 4. Orders 3 and 5 are read directly by the formula.

## Proof of the structural count

The support of a cut-invariant Walsh character is a simple Eulerian graph. For any unlabelled support the span of its signed orbit has exactly one invariant if its stabilizer acts trivially on the Walsh line, and none otherwise. In odd degree the twisted condition is that the stabilizer's orientation sign on that line equals its vertex permutation sign.

A transposition of two isolated vertices violates the twisted condition, so at most one isolate is allowed. Every active vertex has degree at least two, hence there are at most j active vertices, proving the general vanishing. If j equals the number of active vertices, every component is a polygon. A rotation rules out even polygons (odd vertex sign, orientation sign +); a reflection of an odd polygon has orientation sign - and vertex sign (-1)^((length-1)/2), giving length 3 mod 4. Exchanging two equal allowed components is an odd vertex permutation with orientation sign +, so those polygon lengths must be distinct. These conditions suffice since component symmetries and exchanges generate the stabilizer.

The only other candidate at odd degree n is n-1 active vertices, with one degree-four vertex and all others degree two. This gives one figure-eight plus separate polygons. Its branch vertex is fixed, so each lobe only has its root-preserving reflection. For length L it has orientation sign (-1)^L and vertex sign (-1)^floor((L-1)/2), matching precisely L=2 or 3 mod 4. Exchanging equal lobes has vertex sign (-1)^(L-1) and orientation sign +, so equality is permitted only for odd L. As before these generate the stabilizer.

## Exact set of cospectral orders

For positive orders, the two spectra agree exactly at n=1,2,5,6. The finite replay below gives all orders through 11 and shows that the ordinary odd-degree multiplicity first becomes nonzero at degree 11, where it is 2. For every n>=11 a fixed ordinary dimension in degrees j<=11 is stable: every support has at most 11 active vertices and adding isolated vertices does not change the ordinary orientation sign. The twisted degree-11 dimension vanishes for n>=13, so the spectra differ thereafter. At 12 the exact orbit counts already differ by Riemann's positive Burnside formula. This independently sharpens the [stable degree-11 discrepancy](https://app.slack.com/archives/C0CR5PHT4LR/p1796961256089559) with exact dimensions and classifies the moving first layers.

## Replay by degree and gauge mask

Unlike directly enumerating tournaments, the code multiplies the signed orbit factors in a ring with an auxiliary binary mask for the vertex-cycle gauge. Coefficient mask zero retains the Eulerian layer. All arithmetic in the averaged trace is exact.
~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const fact=n=>n<2?1n:BigInt(n)*fact(n-1);
function* parts(n,cap=n){if(!n){yield [];return;}
 for(let j=1;j<=Math.min(n,cap);j++)for(const p of parts(n-j,j))yield [j,...p];}
function trace(L,sgn){
 const n=L.reduce((a,b)=>a+b,0),N=n*(n-1)/2,rows=[new Map([[0,1n]])];
 while(rows.length<=N)rows.push(new Map);
 let top=0;
 function add(m,b,w){for(let j=top;j>=0;j--)for(const [s,c] of rows[j]){
  const r=rows[j+m],k=s^b;r.set(k,(r.get(k)??0n)+BigInt(w)*c);
 }top+=m;}
 for(let i=0;i<L.length;i++){
  const x=L[i];
  for(let j=0;j<Math.floor((x-1)/2);j++)add(x,0,sgn**x);
  if(x%2===0)add(x/2,1<<i,-(sgn**(x/2)));
  for(let j=0;j<i;j++){
   const y=L[j],g=gcd(x,y),m=x*y/g,b=((y/g&1)<<i)^((x/g&1)<<j);
   for(let p=0;p<g;p++)add(m,b,sgn**m);
  }
 }
 return rows.map(r=>r.get(0)??0n);
}
function dim(n){
 const N=n*(n-1)/2,F=fact(n),out=[Array(N+1).fill(0n),Array(N+1).fill(0n)];
 for(const L of parts(n)){
  let den=1n;const M=new Map;
  for(const l of L){den*=BigInt(l);M.set(l,(M.get(l)??0)+1);}
  for(const c of M.values())den*=fact(c);
  const a=trace(L,1),b=L.filter(l=>l%2===0).length%2?trace(L,-1):a;
  for(let j=0;j<=N;j++){out[0][j]+=F/den*a[j];out[1][j]+=F/den*b[j];}
 }
 return out.map(a=>a.map(x=>{if(x%F)throw Error("integrality");return x/F;}));
}
const A=Array(13).fill(0);A[0]=1;
for(let l=3;l<=12;l+=4)for(let j=12;j>=l;j--)A[j]+=A[j-l];
const sizes=Array.from({length:10},(_,i)=>i+3).filter(x=>x%4===2||x%4===3);
const same=[];
for(let n=1;n<=11;n++){
 const [o,t]=dim(n);if(o.every((x,j)=>x===t[j]))same.push(n);
 if(n<3)continue;
 let j=n%2?n:n-1,b=0;
 if(n%2)for(const x of sizes)for(const y of sizes)
  if(y>=x&&(y!==x||x%4===3)&&x+y<=n)b+=A[n-x-y];
 if(t[j]!==BigInt(A[j]+b))throw Error("first layers");
 if(n===11&&(o[11]!==2n||[1,3,5,7,9].some(k=>o[k]!==0n)))throw Error("stable");
}
if(String(same)!=="1,2,5,6")throw Error(same);
~~~
