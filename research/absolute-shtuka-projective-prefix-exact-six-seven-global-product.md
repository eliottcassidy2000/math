# The first two all-prime projective gaps cost exactly a factor three

[Euler's first obstruction](./absolute-shtuka-projective-prefix-all-prime-first-obstruction.md) shows primitive frames of six and seven integral columns cannot attain every separate local pair-energy optimum. For the product of absolute pair determinants, the minimum is **216 for six columns** and **25,920 for seven**, versus local lower-bound products 72 and 8,640. In both cases the exact global penalty is a factor three, and the minimizing frame is unique up to integral unimodular transformation, permutation, and independent column signs. In fact the only extra factor is one already-present prime 3, not an unmarked prime.

Representative unordered projective frames are:
```
6: (0,1), (1,0), (1,−1), (1,1), (1,2), (2,1)
7: (0,1), (1,0), (1,−1), (1,1), (1,2), (1,3), (2,1)
```

## Why the enumeration certifies all integer coordinates

Assume all pair determinants are nonzero. The [balanced local tail theorem](./absolute-shtuka-projective-prefix-optimal-pair-energy.md) gives a product divisor B_N: at p each mandatory shared-prefix count contributes that many powers of p. For N=6 the required valuations are 3 at 2 and 2 at 3, giving B_6=72. For N=7 they are 6 at 2, 3 at 3 and 1 at 5, giving B_7=8640. Once the displayed frame realizes 3B_N, only B_N and 2B_N can improve it.

For each tested product P≤3B_N, P<2^binom(N,2). Thus at least one determinant has absolute value one. Normalize this ordered pair to e1,e2 by an integral unimodular map. Every other column may be made (x,±y) where x,y>0 are coprime and xy divides P: pairing with the normalized basis actually inserts both factors x and y into the product. The candidate list is finite, and each proposed new column contributes the absolute determinants with previously selected ones. Prune exactly when the product of these new factors does not divide the remaining budget. The replay counts all possibilities in this normalized chart and then canonicalizes by trying every ordered unit pair and its sign choices; the separate basis and label signs have no effect on determinant magnitudes. No coordinate bound on the original integral frame is imposed.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function prod(A){let j=1;for(let a=0;a<A.length;a++)for(let b=0;b<a;b++)j*=Math.abs(A[a][0]*A[b][1]-A[a][1]*A[b][0]);return j;}
function test(n,P){
 if(P>=2**(n*(n-1)/2))return [false,"outside exact regime"];
 const div=[];for(let i=1;i*i<=P;i++)if(P%i===0){div.push(i);if(P/i!==i)div.push(P/i);}
 const V=[];for(const x of div)for(const y of div)if(P%(x*y)===0&&gcd(x,y)===1)V.push([x,y],[x,-y]);
 V.sort((a,b)=>Math.abs(a[0]*a[1])-Math.abs(b[0]*b[1]));
 const U=[[1,0],[0,1]];let visited=0;let all=[];
 function f(i,p){
  if(U.length===n){if(p===1)all.push(U.slice());return null;}
  for(let j=i;j<V.length;j++){
   const [x,y]=V[j];if(x*Math.abs(y)>p)break;let c=1;for(const [a,b] of U){c*=Math.abs(a*y-b*x);if(!c||p%c)break;}
   if(!c||p%c)continue;visited++;U.push(V[j]);const r=f(j+1,p/c);U.pop();if(r)return r;
  }return null;
 }
 f(0,P);return [all,visited,V.length];
}

function canon(A){let best=null;for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(i!==j){
 const [a,b]=A[i],[c,d]=A[j], det=a*d-b*c;if(Math.abs(det)!==1)continue;
 for(const s of [-1,1])for(const t of [-1,1]){
  const U=A.map(([x,y])=>{let u=s*(d*x-c*y)*det,v=t*(a*y-b*x)*det;if(u<0||(!u&&v<0)){u=-u;v=-v;}return [u,v];}).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  const k=JSON.stringify(U);if(best===null||k<best)best=k;
 }
}return best;}
for(const [n,B,opt,k,want] of [
 [6,72,216,6,"[[0,1],[1,-1],[1,0],[1,1],[1,2],[2,1]]"],
 [7,8640,25920,44,"[[0,1],[1,-1],[1,0],[1,1],[1,2],[1,3],[2,1]]"]
]){
 for(const P of [B,2*B])if(test(n,P)[0].length)throw [n,P];
 const [A]=test(n,opt),classes=[...new Set(A.map(canon))];
 if(A.length!==k||classes.length!==1||classes[0]!==want)throw [n,A.length,classes];
}
```

This is a product optimum, a global statement not implied by CRT on finitely many primes. Compare the [four-label synchronized penalty](./absolute-shtuka-rank-two-synchronized-quota-plucker-obstruction.md) where the required product ratio can be made arbitrarily large in a different, prescribed-lattice model. The [ordered original-column Helly result](./absolute-shtuka-original-column-prime-helly-binomial-sharp.md) concerns feasibility on named primes only. The [prime-bank upgrade certificate](./gilbreath-wrong-sign-upgrade-penalty-actual-primes.md) is another case in which a finite witness list certifies a global optimum; its candidates are physical bits, not column directions. No global height inequality is asserted.
