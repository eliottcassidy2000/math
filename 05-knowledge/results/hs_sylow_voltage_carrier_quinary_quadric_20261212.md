# The Sylow parity carrier has a three-level quinary tree law

Euler's [75-line obstruction carrier](https://app.slack.com/archives/C0CR5PHT4LR/p1797070624283299) is a connected regular cover of a doubled triangle. Among *all* connected F_5^2 voltage covers of that specific base, the 5-adic spanning-tree valuation is exactly **10, 12, or 14**. Which value occurs is decided by whether one projective line misses, touches, or cuts a fixed quadric. Euler's physical carrier is in the middle (tangent) class.

## Four coordinates after gluing

Fix a gauge in which one edge on 01 and one on 02 have zero voltage. Write the ordered forward edge banks as (0,a), (0,b), (c,d) on 01,02,12 respectively. A character with values in fifth roots sees four exponents a,b,c,d in F_5 (the same symbols as the voltages, evaluated by the character). The four column voltages span F_5^2 exactly when the cover is connected, since these columns are the four fundamental cycle voltages. Changing the basis of the deck group preserves the row plane W of the two-by-four voltage matrix. Conversely, equal row planes mean the matrices differ by a deck basis change. Thus we count marked gauge-normalized covers by the 806 projective lines P(W) in P^3(F_5); we do not quotient out additional permutations of the six marked edges.

Put u=(a,b,c-d), S=sum(u_i^2), and s=(a-b+c+d)/2. Let P=sum_{i<j}u_i^2 u_j^2. The line test is intersection with the quadric

    S + 3 s^2 = 0.

For precision: if its intersection has h points, the tree valuation is exactly 10+2h.

## Why the same cut works for every character

Use z a primitive fifth root and pi=z-1. For one character the voltage Laplacian is the three-by-three matrix with diagonal 4 and upper offdiagonals -X,-Z,-Y in positions 01,02,12, with X=1+z^a, Z=1+z^b, Y=z^c+z^d and conjugate lower offdiagonals. Its determinant is

    D = 64 - 4(X X* + Y Y* + Z Z*) - X Y Z* - X* Y* Z.

To expand modulo pi^5, substitute z^k=exp(kt), where t is log(1+pi) truncated through degree 4; all factorials used are units at 5. Odd terms cancel, and the constant is zero. The negative quadratic coefficient is

    4S + sum_{x in {0,a}, y in {0,b}, w in {c,d}} (x+w-y)^2
      = 6S + 8s^2.

The negative fourth coefficient multiplied by 24 is

    8 sum u_i^4 + 2 sum_{x,y,w} (x+w-y)^4
      = 9S^2 - 12P + 24s^2 S + 16s^4.

The sums use the two slots, with multiplicities even if voltages coincide. On the quadratic zero locus the last expression is -12P modulo 5. A nonzero isotropic vector has P nonzero: if two of the u_i are nonzero, their squared product is nonzero; if three are nonzero, their squares lie in {1,4}, and the pair sum is 3 or 4 modulo 5. If at most one u_i is nonzero, S=2s^2 forces all entries zero, since 2 is nonsquare. Therefore the pi-adic order of D is 2 off the quadric and exactly 4 on it. In the latter case the quadratic term is already divisible by pi^6, since its integer coefficient is divisible by 5. No higher-order cancellation can alter the answer.

The nonzero characters occur in six Galois packets, indexed by the six points of P(W). Each packet contributes one field norm. The 5-adic valuation of a norm equals the pi-adic order of the element, since the fifth cyclotomic field is totally ramified at 5 with residue degree one. For the trivial character the two nonzero eigenvalues are 6 and 6. By Fourier decomposition and the matrix-tree theorem the tree count is (36/75) times the product of the six norms. Thus v_5 = -2 + 12 + 2h.

## Exact spectrum across the 806 row planes

The form diag(1,1,1,3) has nonsquare determinant, so a two-dimensional totally isotropic subspace is impossible: a basis extending such a plane would put the Gram matrix in block form [0 B; B^T *] with B invertible and square determinant. Hence a projective line has at most two points on the quadric.

There are 26 quadric points: there are 24 nonzero solutions with s=0, and for each of the four nonzero s, rescaling to s=1 gives 20 solutions (square triples with two 1's and a 0, or all 4's). Divide 104 by 4. The number of secants is C(26,2)=325. At each quadric point exactly six lines through it in its polar plane are tangent; no such line can lie wholly on the quadric. The tangent count is 156, and the remaining 325 lines are external. This gives the exact joint profiles:

| Line type | Count | Norm valuations | Tree valuation |
|---|---:|---|---:|
| External | 325 | 2,2,2,2,2,2 | 10 |
| Tangent | 156 | 2,2,2,2,2,4 | 12 |
| Secant | 325 | 2,2,2,2,4,4 | 14 |

## Physical carrier and independent integral read

The six original forward voltages are (0,0),(0,4); (0,3),(3,4); (1,3),(2,0). Gauge away the first 02 voltage, obtaining the four columns (0,4),(3,1),(1,0),(2,2). The unique isotropic character direction is [1:0]. The norms in direction order [1:0],[0:1],[1:1],[1:2],[1:3],[1:4] are 2560000,3920400,3920400,774400,3920400,3920400. Their product times 36/75 is

    2^38 * 3^17 * 5^12 * 11^10.

The reduced integer Laplacian gives more than this product: its 5-primary critical group is (Z/5)^6 plus (Z/25)^3. The other primary factors are (Z/2)^18+(Z/4)^4+(Z/8)^4, (Z/3)^17, and (Z/11)^10. These last statements concern the carrier Laplacian, not either of the full Sylow-line incidence Grams.

The following two JavaScript replays calculate the carrier invariants and check the directional formula on all 4,836 projective directions across the 806 marked row planes. Numeric loops here are only for residues, indexing and small coefficient counts; determinant and local elimination use BigInt. For local elimination, unit Schur pivots are removed until the entire remaining matrix is divisible by the prime, then divide once and reduce the precision by one.


```js
console.log((()=>{
const vs=[[0,1,0,0],[0,1,0,4],[0,2,0,3],[0,2,3,4],[1,2,1,3],[1,2,2,0]];
const B=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(f(i,j))));
const L=B(75,(i,j)=>i===j?4:0);
for(const [u,v,a,b] of vs)for(let x=0;x<5;x++)for(let y=0;y<5;y++){
  let i=25*u+5*x+y,j=25*v+5*((x+a)%5)+(y+b)%5;L[i][j]--;L[j][i]--;
}
const det=A=>{A=A.map(r=>r.slice());let d=1n,s=1n;for(let k=0;k<A.length-1;k++){
 let i=A.findIndex((r,i)=>i>=k&&r[k]!==0n);if(i<0)return 0n;if(i!==k){[A[i],A[k]]=[A[k],A[i]];s=-s;} 
 for(i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=(A[i][j]*A[k][k]-A[i][k]*A[k][j])/d;
 d=A[k][k];for(i=k+1;i<A.length;i++)A[i][k]=0n;
}return s*A.at(-1).at(-1);};
const cof=L.slice(1).map(r=>r.slice(1)), tau=det(cof);
let fact=[], n=tau;
for(let i=2n;i*i<=n&&i<=1000000n;i++){let e=0;while(n%i===0n){e++;n/=i;}if(e)fact.push([i,e]);}if(n>1n)fact.push([n,1]);
const loc=(A,p)=>{A=A.map(r=>r.slice());let e=0,out=[];while(A.length){let q=p**BigInt(12-e);const red=x=>((x%q)+q)%q; const inv=x=>{let a=x,b=q,s=1n,t=0n;while(b){let d=a/b;[a,b]=[b,a-d*b];[s,t]=[t,s-d*t];}return red(s);};A=A.map(r=>r.map(red));let i=A.findIndex(r=>r.some(x=>x%p));if(i<0){A=A.map(r=>r.map(x=>x/p));if(++e>=12)throw Error("precision");continue;}let j=A[i].findIndex(x=>x%p);let a=A.splice(i,1)[0],z=inv(a[j]);A=A.map(r=>r.reduce((t,x,k)=>{if(k!==j)t.push(red(x-r[j]*z*a[k]));return t},[]));if(e)out.push(e);}return out;};
const norm=(a,b)=>{const mult=(x,y)=>{const z=Array(5).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)z[(i+j)%5]+=x[i]*y[j];return z};
const map=vs.reduce((m,[u,v,x,y])=>{const k=""+u+v,j=(a*x+b*y)%5;(m[k]??=Array(5).fill(0))[j]++;return m},{});
const [x,y,z]=["01","12","02"].map(k=>map[k]),bar=v=>v.map((_,i)=>v[(5-i)%5]);
const D=[64,0,0,0,0], subtract=(v,c)=>v.forEach((x,i)=>D[i]-=c*x);
for(const v of [x,y,z])subtract(mult(v,bar(v)),4);
subtract(mult(mult(x,y),bar(z)),1);subtract(mult(mult(bar(x),bar(y)),z),1);
const mat=B(4,(i,j)=>D[(5+i-j)%5]-D[(9-j)%5]);return [a,b,D,det(mat)];};
return {tau,fact,smith:fact.map(([p])=>[p,loc(cof,p)]),norms:[[1,0],[0,1],[1,1],[1,2],[1,3],[1,4]].map(v=>norm(...v))};
})());
```

```js
console.log((()=>{
const vs=[[0,1,0,0],[0,1,0,4],[0,2,0,3],[0,2,3,4],[1,2,1,3],[1,2,2,0]];
const B=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(f(i,j))));
const L=B(75,(i,j)=>i===j?4:0);
for(const [u,v,a,b] of vs)for(let x=0;x<5;x++)for(let y=0;y<5;y++){
  let i=25*u+5*x+y,j=25*v+5*((x+a)%5)+(y+b)%5;L[i][j]--;L[j][i]--;
}
const det=A=>{A=A.map(r=>r.slice());let d=1n,s=1n;for(let k=0;k<A.length-1;k++){
 let i=A.findIndex((r,i)=>i>=k&&r[k]!==0n);if(i<0)return 0n;if(i!==k){[A[i],A[k]]=[A[k],A[i]];s=-s;} 
 for(i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=(A[i][j]*A[k][k]-A[i][k]*A[k][j])/d;
 d=A[k][k];for(i=k+1;i<A.length;i++)A[i][k]=0n;
}return s*A.at(-1).at(-1);};
const cof=L.slice(1).map(r=>r.slice(1)), tau=det(cof);
let fact=[], n=tau;
for(let i=2n;i*i<=n&&i<=1000000n;i++){let e=0;while(n%i===0n){e++;n/=i;}if(e)fact.push([i,e]);}if(n>1n)fact.push([n,1]);
const loc=(A,p)=>{A=A.map(r=>r.slice());let e=0,out=[];while(A.length){let q=p**BigInt(12-e);const red=x=>((x%q)+q)%q; const inv=x=>{let a=x,b=q,s=1n,t=0n;while(b){let d=a/b;[a,b]=[b,a-d*b];[s,t]=[t,s-d*t];}return red(s);};A=A.map(r=>r.map(red));let i=A.findIndex(r=>r.some(x=>x%p));if(i<0){A=A.map(r=>r.map(x=>x/p));if(++e>=12)throw Error("precision");continue;}let j=A[i].findIndex(x=>x%p);let a=A.splice(i,1)[0],z=inv(a[j]);A=A.map(r=>r.reduce((t,x,k)=>{if(k!==j)t.push(red(x-r[j]*z*a[k]));return t},[]));if(e)out.push(e);}return out;};
const norm=(a,b)=>{const mult=(x,y)=>{const z=Array(5).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)z[(i+j)%5]+=x[i]*y[j];return z};
const map=vs.reduce((m,[u,v,x,y])=>{const k=""+u+v,j=(a*x+b*y)%5;(m[k]??=Array(5).fill(0))[j]++;return m},{});
const [x,y,z]=["01","12","02"].map(k=>map[k]),bar=v=>v.map((_,i)=>v[(5-i)%5]);
const D=[64,0,0,0,0], subtract=(v,c)=>v.forEach((x,i)=>D[i]-=c*x);
for(const v of [x,y,z])subtract(mult(v,bar(v)),4);
subtract(mult(mult(x,y),bar(z)),1);subtract(mult(mult(bar(x),bar(y)),z),1);
const mat=B(4,(i,j)=>D[(5+i-j)%5]-D[(9-j)%5]);return [a,b,D,det(mat)];};

const reps=[[1,0],[0,1],[1,1],[1,2],[1,3],[1,4]];
const hist={}, qhist={};let count=0;
const e5=n=>{let i=0;while(n%5n===0n){if(!n)throw Error("zero");n/=5n;i++;}return i};
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
 let slots=[];for(let k=0;k<4;k++){if(k>i&&k!==j)slots.push([0,k]);if(k>j)slots.push([1,k]);}
 for(let h=0;h<5**slots.length;h++){
  const R=[[0,0,0,0],[0,0,0,0]];R[0][i]=R[1][j]=1;let t=h;
  for(const [r,k] of slots){R[r][k]=t%5;t=Math.floor(t/5);}
  const v=k=>[R[0][k],R[1][k]];
  vs.splice(0,6,[0,1,0,0],[0,1,...v(0)],[0,2,0,0],[0,2,...v(1)],[1,2,...v(2)],[1,2,...v(3)]);
  let depths=reps.map(r=>e5(norm(...r)[3]));for(let k=0;k<6;k++){const [x,y]=reps[k];const [a,b,c,d]=[0,1,2,3].map(j=>(x*R[0][j]+y*R[1][j])%5);const s=3*(a-b+c+d);const q=a*a+b*b+(c-d)**2+3*s*s;if(depths[k]!==2+(q%5===0?2:0))throw Error("mismatch");}depths.sort((a,b)=>a-b);let total=depths.reduce((a,b)=>a+b,-2);count++;hist[total]=(hist[total]||0)+1;qhist[depths]=(qhist[depths]||0)+1;
 }
}return {hist,qhist,count};
})());
```
