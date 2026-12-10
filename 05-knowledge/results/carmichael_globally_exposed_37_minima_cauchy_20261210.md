# Three globally exposed minimum supports containing both 3 and 7

December 10, 2026. This fills a concrete gap in [the initial insertion scan](carmichael_minimum_toggle_obstructions_cauchy_20261210.md): every unique minimum in that finite small scan allowed insertion of 3 or 7, but it does not hold globally. Here both are already in the unique global minimum. An insertion of 43 still gives a cost-one successor, so these are **not** insertion-isolated or Carmichael counterexamples.

Let D=3^15·7^b with b=15,19,27, and let the support cost be v₂(φ) on odd representatives with odd totient part D. The unique global minimum in all three cases is {3,7}, represented by 3^15·7^(b+1), of cost two. The full next-grade census is:

| b | odd part D | supports at grade 2 | supports at grade 3 | grade-3 supports containing neither 3 nor 7 |
|---|---:|---:|---:|---:|
| 15 | 68122318582951682301 | 1 | 90 | 17 |
| 19 | 163561686917666989204701 | 1 | 85 | 11 |
| 27 | 942900576304653577034249529501 | 1 | 111 | 16 |

Thus at totient 4D there are exactly two integer preimages. At the very next totient on this odd-part rail, 8D, there are exactly 181,171,223 respectively. At fixed target 2^t D a support of cost t contributes two lifts (odd and once-even), while a support of smaller cost contributes one lift. These counts use the [support reduction](cauchy_totient_support_switches_20261210/README.md).

## Why this is global

For every selected p in a cost-at-most-three support, p−1 must be 2^w·3^i·7^j with 1≤w≤3, 0≤i≤15, 0≤j≤b. This enumerates every possible selected prime, including those not dividing D. A cost-bounded subset is admissible exactly when its odd exponent demands fit and every positive residual exponent belongs to a selected prime (here 3 or 7). The residual exponents fix the powers of the selected primes afterward.

Cost zero is impossible. At cost one the only possible prime is 2D+1: a selected 3 could not supply the 7 row, and a selected 7 alone consumes only one unit of the 3 row. At cost two a one-prime support would require 4D+1; otherwise examine pairs of weight-one primes. The replay verifies the two singleton candidates composite and excludes every cost-two pair except {3,7} by exact compositeness witnesses and the row equations. At grade three it also certifies each prime candidate by a complete factorization of p−1 and a Lucas witness for each prime factor. Strong probable-prime tests are used only to rule candidates out, never to accept a prime. For these three odd parts, the 43 insertion uses residual 3·7, but the displayed counts show there are other successors not obtainable by a single insertion into the minimum.

## Exact replay (JavaScript)

```js
function pow(a,e,n){
 let x=1n;
 while(e){if(e&1n)x=x*a%n; a=a*a%n; e>>=1n;}
 return x;
}
function composite(n){
 for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n])
  if(n%p===0n)return n!==p;
 let d=n-1n,s=0;while(d%2n===0n){d/=2n;s++;}
 for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){
  a%=n;if(!a)continue;
  let x=pow(a,d,n);if(x===1n||x===n-1n)continue;
  for(let i=1;i<s&&x!==n-1n;i++)x=x*x%n;
  if(x!==n-1n)return true;
 }
 return false; // not certified composite; no primality claim
}
function verify(A,B){
 const a=BigInt(A),b=BigInt(B),D=3n**a*7n**b;
 if(!composite(2n*D+1n)||!composite(4n*D+1n))
   throw Error("singleton not excluded");
 const possible=[];
 for(let i=0;i<=A;i++)for(let j=0;j<=B;j++){
  const p=2n*3n**BigInt(i)*7n**BigInt(j)+1n;
  if(!composite(p))possible.push({p,i,j});
 }
 const pairs=[];
 for(let i=0;i<possible.length;i++)for(let j=i+1;j<possible.length;j++){
  const P=possible[i],Q=possible[j],a0=A-P.i-Q.i,b0=B-P.j-Q.j;
  if(a0<0||b0<0)continue;
  if(a0>0&&P.p!==3n&&Q.p!==3n)continue;
  if(b0>0&&P.p!==7n&&Q.p!==7n)continue;
  pairs.push([P.p.toString(),Q.p.toString()].sort().join(","));
 }
 if(pairs.join(";")!=="3,7")throw Error("some weight-two support not excluded");
 // 43 is prime by trial division, and (43-1)/2=3*7 fits residual 3^(A-1)*7^B.
 return D.toString();
}
function gcd(a,b){a=a<0n?-a:a;while(b){const r=a%b;a=b;b=r;}return a;}
function cert(n,F){
 if(composite(n))return false;
 for(const p of F)if(![2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n].some(a=>pow(a,n-1n,n)===1n&&gcd(pow(a,(n-1n)/p,n)-1n,n)===1n))
  throw Error("prime not certified "+n);
 return true;
}
function census(A,B,W){
 const c=[];
 for(let w=1;w<=W;w++)for(let i=0;i<=A;i++)for(let j=0;j<=B;j++){
   const p=2n**BigInt(w)*3n**BigInt(i)*7n**BigInt(j)+1n;
   if(cert(p,[2n,...(i?[3n]:[]),...(j?[7n]:[])]))c.push({p:String(p),w,i,j});
 }
 const out=Array.from({length:W+1},()=>[]);
 function dfs(start,a,b,w,S){
  if((!a||S.includes("3"))&&(!b||S.includes("7")))out[w].push(S);
  for(let v=start;v<c.length;v++){
   const f=c[v];if(f.w+w>W||f.i>a||f.j>b)continue;
   dfs(v+1,a-f.i,b-f.j,w+f.w,S.concat(f.p));
  }
 }
 dfs(0,A,B,0,[]);return out;
}
const expected=[[15,"68122318582951682301",90,17],
 [19,"163561686917666989204701",85,11],
 [27,"942900576304653577034249529501",111,16]];
for(const [b,D,count,neither] of expected){
 if(verify(15,b)!==D)throw Error("odd part");
 const out=census(15,b,3);
 if(out.map(v=>v.length).join()!==[0,0,1,count].join() ||
    !out[3].some(v=>v.includes("3")&&v.includes("7")&&v.includes("43")) ||
    out[3].filter(v=>!v.includes("3")&&!v.includes("7")).length!==neither)
   throw Error("census for b="+b);
}
```

These are finite witnesses, not an exhaustive smallest-witness claim or an infinite family. The next useful exposure test is for a richer globally minimizing support, beyond the universal two-prime starter.
