# The two Petersen 60s: an integral compatibility test

The two sides of the [4-regular incidence](https://github.com/eliottcassidy2000/math/commit/b9c94c4472a002f51bfa42fcac0aba50bd479849) are optimal crossing schemes and planarizing edge-deletion pairs. A column of M in Z^(60×60) records the four deletion pairs obtained by removing one edge from each of the two crossings of that scheme. Rows correspond to deletion pairs. This concerns signed integer combinations, not nonnegative multiplicities.

**Exact results.** The rational rank is 45. In its rational image the integer image has index 128, with finite quotient (Z/2)^5 ⊕ Z/4. Over any odd prime the rank is still 45; at 2 it is 39. There is an explicit test for lifting an integer deletion report to integer crossing coefficients: check the rational image, five named ordinary degree parities, and one marked mod-4 report. Checking all fifteen degree parities alone still leaves one unresolved bit.

## Local degree and the marked carry

Treat deletion pairs as edges of a graph whose vertices are the fifteen original edges. For any one scheme, its four deletion repairs form a square there, hence every vertex receives even degree. For an integer report y in S=span_Q(M)∩Z^60 let d_e(y) be the corresponding incident sum. One may take the following five e in the two-subset labeling of Petersen:

    01–23, 01–24, 02–13, 02–14, 03–14.

The sixth read is dot(y,w) mod 4. Order deletion pairs by the increasing code 15 min(i,j)+max(i,j), with Petersen edge indices i listed lexicographically by endpoints. The computed row reduced mod 4 is

    230012222330220011002000112313013331311113000002220000000000

Every M-column passes these six tests. The total report itself is not the missing marked test. To certify sufficiency, integer Euclidean row and column operations give Smith diagonal 1^39, 2^5, 4, 0^15. The first 45 columns of the inverse left row transform give a basis of S. On that basis the five named degree tests and the reduction of w mod 2 have rank six. Thus the joint homomorphism S→(Z/2)^5⊕Z/4 is onto: surjectivity modulo twice the codomain implies surjectivity through the two successive binary levels. Its kernel has index 128, equal to the Smith index, and contains image_Z(M). The rank of all fifteen degree forms mod 2 on S is six (they are already constrained to vanish on M, and the Smith quotient has only six binary characters; the replay of their six independent pivots is a separate check). Consequently the degree-only kernel has index 64.

## Real reconstruction and parity are different

For the Gram matrix MMᵀ, the characteristic polynomial factors as

    x^15 (x-1)^6 (x-4)^6 (x-5)^5 (x-6)^4 (x-8)^5 (x-16)
       · (x²-10x+4)^4 · (x²-13x+24)^5.

On the recoverable real subspace the smallest singular value of M is √(5−√21) and the largest is 4. Thus the optimal Euclidean inverse on that subspace has norm 1/√(5−√21). None of these real bounds implies the integral carry condition, and the 15 rational null directions are independent of the six binary-level compatibility tests.

The archive transfers are the [Paley Smith comparison](https://github.com/eliottcassidy2000/math/commit/d0b20381ae7b9a554f6abfbc745d7cf0b1cf951d) for separating rational rank from saturation; the [Golay/Moore code](https://github.com/eliottcassidy2000/math/commit/661414a355008c1ac8a96aceb6d030a42b305c8a) for calculating on named parity supports; and [signed Collatz Tait coloring](https://github.com/eliottcassidy2000/math/commit/24a765099147c865aa8a8d45ed8d70037ec49d87) for local parity constraints that survive global gluing. This matrix is not the adjacency matrix of the 15-vertex repair graph and does not use its Smith index.

## Exact replay

Append below to the replay in the [crossing census](https://github.com/eliottcassidy2000/math/commit/e94bb43511971711dc6365b7b05ea6faea691132). The code uses BigInt Euclidean elimination and Newton identities, with no floating point eigenvalue estimates. The sign of the last Smith pivot does not matter for the mod-4 test.

```js
const sc=[...new Map(acts.map(a=>{const p=G.p.map(k=>a[k]),q=G.q.map(k=>a[k]);return [code(p,q),[p,q]];})).values()];
const code2=(a,b)=>15*Math.min(a,b)+Math.max(a,b);
const dr=[...new Set(sc.flatMap(([p,q])=>p.flatMap(x=>q.map(y=>code2(x,y)))))].sort((a,b)=>a-b);
const M=dr.map(d=>sc.map(([p,q])=>p.some(x=>q.some(y=>code2(x,y)===d))?1:0));
function smith(M){
 const A=M.map(r=>r.map(BigInt)),n=A.length,m=A[0].length,D=[], T=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j))), U=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
 function swap(i,j){[A[i],A[j]]=[A[j],A[i]];[T[i],T[j]]=[T[j],T[i]];for(const r of U)[r[i],r[j]]=[r[j],r[i]];}
 const abs=x=>x<0n?-x:x;
 function col(i,j){ for(let k=0;k<n;k++)[A[k][i],A[k][j]]=[A[k][j],A[k][i]]; }
 for(let k=0;k<Math.min(n,m);k++){
  let pi=-1,pj=-1;
  for(let i=k;i<n;i++)for(let j=k;j<m;j++)if(A[i][j]&&(pi<0||abs(A[i][j])<abs(A[pi][pj]))){pi=i;pj=j;}
  if(pi<0)break;
  swap(k,pi);col(k,pj);
  while(true){
   let more=false;
   for(let i=k+1;i<n;i++)if(A[i][k]){
    const q=A[i][k]/A[k][k];for(let j=k;j<m;j++)A[i][j]-=q*A[k][j];
    for(const r of U)r[k]+=q*r[i];for(let z=0;z<n;z++)T[i][z]-=q*T[k][z];
    if(A[i][k]){swap(k,i);more=true;break;}
   }
   if(more)continue;
   for(let j=k+1;j<m;j++)if(A[k][j]){
    const q=A[k][j]/A[k][k];for(let i=k;i<n;i++)A[i][j]-=q*A[i][k];
    if(A[k][j]){col(k,j);more=true;break;}
   }
   if(more)continue;
   let bad=-1;
   for(let i=k+1;i<n&&bad<0;i++)for(let j=k+1;j<m;j++)if(A[i][j]%A[k][k]){bad=i;break;}
   if(bad<0)break;
   for(let j=k;j<m;j++)A[k][j]+=A[bad][j];
   for(const r of U)r[bad]-=r[k];for(let z=0;z<n;z++)T[k][z]+=T[bad][z];
  }
  D.push(abs(A[k][k]));
 }
 if(D.some((x,i)=>i&&x%D[i-1])||A.some((r,i)=>r.some((x,j)=>i!==j&&x)))throw Error('not Smith');
 return {D,U,T};
}const {D:diag,U,T:R}=smith(M);
const forms=[R[44].map(x=>Number(x&1n)),...Array.from({length:15},(_,e)=>dr.map(x=>Number(Math.floor(x/15)===e||x%15===e)))];
const bits=forms.map(f=>f.reduce((s,x,i)=>x?s^U[i].slice(0,45).reduce((a,b,j)=>a^((b&1n)<<BigInt(j)),0n):s,0n));
const basis=new Map, keep=[];bits.forEach((x,i)=>{while(x){const b=x&-x;if(!basis.has(b)){basis.set(b,x);keep.push(i-1);break;}x^=basis.get(b);}});
if(keep.join()!=="-1,0,1,3,4,7"||diag.length!==45||diag.slice(0,39).some(x=>x!==1n)||diag.slice(39).join()!=="2,2,2,2,2,4")throw Error("Smith / basis");
if(M[0].some((_,j)=>R[44].reduce((s,x,i)=>s+x*BigInt(M[i][j]),0n)%4n!==0n))throw Error("mod4");
console.log({diagonal:diag.map(String),keep,phase:R[44].map(x=>Number((x%4n+4n)%4n)).join("")});

const gram=M.map(r=>M.map(s=>r.reduce((t,x,i)=>t+BigInt(x*s[i]),0n)));
const sparse=gram.map(r=>r.flatMap((x,i)=>x?[[i,x]]:[]));
let pow=Array.from({length:60},(_,i)=>Array.from({length:60},(_,j)=>BigInt(i===j))),tr=[],actual=[1n];
for(let k=1;k<=60;k++){
 const np=sparse.map(r=>Array.from({length:60},(_,j)=>r.reduce((t,[l,x])=>t+x*pow[l][j],0n)));pow=np;
 tr.push(pow.reduce((s,r,i)=>s+r[i],0n));
 const n=tr.reduce((s,x,i)=>s+x*actual[k-1-i],0n);if(n%BigInt(k))throw Error("Newton");actual.push(-n/BigInt(k));
}
let expected=[1n];
function mul(Q){const v=Array(expected.length+Q.length-1).fill(0n);
 expected.forEach((x,i)=>Q.forEach((y,j)=>v[i+j]+=x*BigInt(y)));expected=v;}
for(const [x,m] of [[0,15],[1,6],[4,6],[5,5],[6,4],[8,5],[16,1]])for(let j=0;j<m;j++)mul([1,-x]);
for(let j=0;j<4;j++)mul([1,-10,4]);
for(let j=0;j<5;j++)mul([1,-13,24]);
if(expected.join()!==actual.join())throw Error("characteristic polynomial");
const evenBits=dr[0]===undefined?[]:Array.from({length:15},(_,e)=>dr.reduce((s,d,i)=>
 (Math.floor(d/15)===e||d%15===e)?s^U[i].slice(0,45).reduce((a,b,j)=>a^((b&1n)<<BigInt(j)),0n):s,0n));
const evenBasis=new Map;for(let x of evenBits)while(x){const l=x&-x;if(!evenBasis.has(l)){evenBasis.set(l,x);break;}x^=evenBasis.get(l);}
if(evenBasis.size!==6)throw Error("degree-only index");
```
