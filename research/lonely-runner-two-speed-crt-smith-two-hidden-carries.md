# Two actual runners can produce two nonunit Smith directions

The [single-runner winding rule](https://github.com/eliottcassidy2000/math/blob/c0aa1dabc18a6cec8c76bcd2761d108475b51eb6/research/lonely-runner-crt-interval-tensor-smith-winding.md) permits at most one nonunit Smith factor. It does not survive taking the union of two physical bad-time masks at threshold 1/16.

* On the `17 × 16` clock, use speeds **1 and 7**. The union mask has Smith factors **fourteen 1s, 2, 8**. The rank is 16 in characteristic zero and 14 in characteristic two; the two hidden directions require different precisions (mod 4 and mod 16 to see the respective transformed entries).
* For **every odd P>96 coprime to 3**, use the `P × 32` clock and speeds **3 and 8P+h**, with h=1 when P≡1 mod 4 and h=−1 otherwise. The Smith factors are **twenty-nine 1s, 2, 2**, and one zero column direction. The rank is 31 over Q and 29 over F₂. Both chosen speeds are units on the clock.

These are unions, not independently chosen phases. In both examples the rows and columns index residues of one time t and a single entry is 1 when either runner is strictly too close to an integer.

## A fixed matrix for the whole infinite family

Represent time by t=32b+Pc modulo 32P, with 0≤b<P and 0≤c<32. These CRT coordinates differ from the native residues only by row and column permutations. Put x=b/P. Up to sign, the two distances to an integer are those of

    3(x+c/32)   and   x+9c/32.

For the second expression multiply its speed by h, which does not change distance. The 8hb term is integral, and 1+8hP≡9 (mod 32). Every breakpoint of either test is a multiple of 1/96. Since P is coprime to 96 and P>96, every open cell contains a row, no internal breakpoint is sampled, and x=0 is sampled separately. Thus all P yield one fixed integral row lattice. Read cells at x=m/192, m odd from 1 to 191, plus m=0. The exact replay eliminates 29 unit pivots. The trailing three coordinates generate exactly

    2Z·(1,0,1) + 2Z·(0,1,0).

The two primitive vectors extend to an integer basis, which proves both nonunit factors are exactly 2, not merely even.

For the small 17-by-16 example the same pivot algorithm leaves twelve units and an explicit five-by-four corner. Its determinantal divisors are 1, 1, 2, 16 (the gcds of its minors of sizes 1 through 4). The residual factors are therefore 1, 1, 2, 8.

This is a transfer of the [atlas's marked integral precision test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md#marked-local-arithmetic). It also contrasts with the [22-time physical seam](https://github.com/eliottcassidy2000/math/blob/87a62b8a5c3437f896d2df51fb3d32de36bcfbfa/research/lonely-runner-twenty-two-time-cover-tensor-and-recursion.md), where the unit pivots account for all the rational rank. Each finite elimination is certified by a decrease in the remaining columns. A program can refer to its own verifier without guaranteeing this decrease, and the calculation does not settle a prime gate or Lonely Runner.

```js
function unitPivot(A){
 const n=A.length,m=A[0].length;let k=0;
 for(;k<Math.min(n,m);k++){
  let p=-1,q=-1;
  for(let i=k;i<n&&p<0;i++)for(let j=k;j<m;j++)if(A[i][j]===1n||A[i][j]===-1n){p=i;q=j;break;}
  if(p<0)break;
  [A[k],A[p]]=[A[p],A[k]];
  for(let i=0;i<n;i++)[A[i][k],A[i][q]]=[A[i][q],A[i][k]];
  for(let i=k+1;i<n;i++)if(A[i][k]){
   const d=A[i][k]*A[k][k];for(let j=k+1;j<m;j++)A[i][j]-=d*A[k][j];A[i][k]=0n;
  }
 }
 return [k,A.slice(k).map(r=>r.slice(k)).filter(r=>r.some(Boolean))];
}
const bad=(x,n)=>{const r=x%n;return 16*Math.min(r,n-r)<n;};
const S=Array.from({length:17},()=>Array(16).fill(0n));
for(let t=0;t<272;t++)S[t%17][t%16]=BigInt(bad(t,272)||bad(7*t,272));
const [k,A]=unitPivot(S);
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function subsets(n,k,i=0){return k===0?[[]]:Array.from({length:n-i},(_,j)=>j+i).flatMap(v=>subsets(n,k-1,v+1).map(t=>[v,...t]));}
function det(a){if(!a.length)return 1n;return a[0].reduce((s,x,j)=>s+(j%2?-1n:1n)*x*det(a.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);}
const D=[1,2,3,4].map(k=>subsets(A.length,k).flatMap(I=>subsets(4,k).map(J=>det(I.map(i=>J.map(j=>A[i][j]))))).reduce(gcd,0n));
if(k!==12||D.join()!=="1,1,2,16")throw Error("small clock");
const B=Array.from({length:97},(_,i)=>i===0?0:2*i-1).map(m=>
 Array.from({length:32},(_,c)=>BigInt(bad(3*(m+6*c),192)||bad(m+54*c,192))));
const [l,C]=unitPivot(B);
if(l!==29||[...new Set(C.map(x=>x.join()))].sort().join(";")!=="0,2,0;2,0,2;2,2,2")throw Error("stable family");
```
