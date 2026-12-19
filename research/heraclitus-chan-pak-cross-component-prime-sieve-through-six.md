# Cross-component square divisors in the odd Chan–Pak lift

This strengthens [Littlewood's componentwise square-divisor sieve](https://github.com/eliottcassidy2000/math/blob/0e7f63234f7361fb61f356fdecccde90aec7344d/research/littlewood-chan-pak-small-suffix-component-square-divisor-sieve.md). It is an exact obstruction for this norm-form construction; passing it is not a primality certificate.

## Globally good suffixes are independent sets

Use the [ordered-component transfer](https://github.com/eliottcassidy2000/math/blob/6e784689c9036e58976e45d73572f012ed9e485d/research/littlewood-chan-pak-odd-mirror-ordered-component-prime-sieve.md). For a fixed marked core write H₀ for Hamilton paths, S₀ for paths starting at the mark, and U₀ for the augmented two-path count. For suffix blocks B_i put P=∏ H(B_i), V=∏ D(B_i). With no prefix the lifted count is

    (H₀P)² + 2(U₀V−S₀P)².

With a transitive nonempty prefix it is instead (H₀P)²+2(U₀V)²; a nontransitive prefix adds its own square factor. In either case **gcd(P,V)² divides the lift count**, independently of the mark and prefix. It can be strictly stronger than multiplying the individual gcd obstructions. For example the two individually admissible profiles (5,32) and (11,100) give P=55 and V=3200, so using both forces 25 in the lifted count.

More generally, after discarding profiles with gcd(H_i,D_i)>1, make two profiles incompatible if gcd(H_i,D_j)>1 or gcd(H_j,D_i)>1. A multiset of blocks has gcd(P,V)=1 exactly when its support is independent: a prime in both products either hits one block twice or hits two distinct blocks across the two registers. Repetitions of a compatible profile are unrestricted by this particular test. In the mixed example a copies of the first type and b of the second force 5^(2 min(a,2b)).

There is a further core-dependent screen even after passing this graph test. At any prime q dividing P, gcd(P,V)=1 implies K≡U₀V mod q, in either prefix regime. Thus a prime q common to P and U₀ still rules out a prime output. In particular it is not enough to certify all the suffix components independently of the marked core.

## Exact census through six vertices

Count labelled strong tournaments and compute H by subset path DP and D by complementary subset summation. Counting distinct (H,D) profiles by order, the totals at orders 3,4,5,6 are 1,1,5,16; of these 0,1,1,11 have coprime registers. The passing order-six profiles are

    (17,224), (19,256), (23,272), (23,296), (25,304), (29,320),
    (31,328), (37,352), (37,376), (41,416), (43,424).

Together with the two smaller profiles the incompatibility graph has thirteen vertices and ten edges. Its largest independent supports have size seven; there are exactly twenty, all including (43,424), the only isolated vertex. One is {(5,32),(17,224),(19,256),(31,328),(37,352),(37,376),(43,424)}. A singleton component has profile (1,2) and never creates a conflict, since H is odd. Profiles with the same H can have different compatibility: switching between (23,272) and (23,296) exchanges a conflict with H=17 for conflicts with H=37.

No finite congruence claim about arbitrary tournaments follows from this construction-specific factor test.

## Replay

```js
function scan(n){
 const N=1<<n,pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const hist={};const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let x=0;x<1<<pairs.length;x++){
  const A=Array(n).fill(0);
  pairs.forEach(([i,j],k)=>{if(x>>k&1)A[i]|=1<<j;else A[j]|=1<<i;});
  let reach=1;for(let z=0;z<n;z++)for(let i=0;i<n;i++)if(reach>>i&1)reach|=A[i];
  let back=1;for(let z=0;z<n;z++)for(let i=0;i<n;i++)if(A[i]&back)back|=1<<i;
  if(reach!==N-1||back!==N-1)continue;
  const dp=new Uint32Array(N*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
  const h=[1];for(let s=1;s<N;s++){h[s]=0;for(let i=0;i<n;i++){const c=dp[s*n+i];h[s]+=c;if(c)for(let j=0;j<n;j++)if((A[i]&~s)>>j&1)dp[(s|(1<<j))*n+j]+=c;}}
  let D=0;for(let s=0;s<N;s++)D+=h[s]*h[(N-1)^s];
  let H=h[N-1], key=[H,D].join(":");hist[key]=(hist[key]||0)+1;
 }
 return Object.entries(hist).map(([p,count])=>[...p.split(":").map(Number),count]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const all=[];for(let n=3;n<=6;n++){let e=scan(n);all.push(...e.filter(([h,d])=>gcd(h,d)===1).map(([h,d,c])=>[n,h,d,c]));console.log({n,profiles:e.length,viable:all.filter(r=>r[0]===n)});}
const ok=(a,b)=>gcd(a[1],b[2])===1&&gcd(b[1],a[2])===1;
let best=[];
function walk(s,L){if(L.length>best.length)best=L;
 for(let i=s;i<all.length;i++)if(L.every(j=>ok(all[i],all[j])))walk(i+1,[...L,i]);
}
walk(0,[]);
console.log({best:best.map(i=>all[i]),bad:all.flatMap((a,i)=>all.slice(i+1).filter(b=>!ok(a,b)).map(b=>[a.slice(1,3),b.slice(1,3)]))});
let tops=[];
for(let m=0;m<1<<all.length;m++){
 const a=all.filter((_,i)=>m>>i&1);
 if(a.length===7&&a.every((v,i)=>a.slice(i+1).every(w=>ok(v,w))))tops.push(a);
}
if(best.length!==7||tops.length!==20||all.filter(x=>tops.every(t=>t.includes(x))).map(x=>x[1]).join()!=="43")throw Error("independent supports");
```
