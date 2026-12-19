# Two pinned terminal primes: sharp all-prime Gilbreath aliases through seven moments

[Gauss's two-sided Pascal barrier](https://github.com/eliottcassidy2000/math/blob/f9f3ff65f07eb8e449f1dcc5371a485b948f3a61/research/gilbreath-two-sided-pins-sharp-moment-width.md) gives the sharp integer width for a mod-four distinction when the first two and last two entries are pinned. Here are **all-prime witnesses at that width for every order 0 through 7**, with exact apices 1 and 3, the same comparison sheet including ties, all parities, and all gap moments through the stated order. The initial pins are strengthened to the indicated number of consecutive primes starting at 2.

| Moment order m | Sharp width | Actual primes pinned at the start | Common last two primes |
|---:|---:|---:|---|
| 0 | 7 | 4 | 269, 701 |
| 1 | 7 | 3 | 167, 281 |
| 2 | 11 | 6 | 223, 307 |
| 3 | 11 | 5 | 241, 257 |
| 4 | 11 | 4 | 2393, 5171 |
| 5 | 11 | 3 | 2437, 3011 |
| 6 | 19 | 10 | 19867, 32647 |
| 7 | 19 | 9 | 67843, 86369 |

In particular the sixth-order jump from width ten with just one terminal pin to width nineteen with two terminal pins is sharp for prime entries, even with **ten actual consecutive primes pinned at the start** (through 29). The two width-n rows differ by a 2-scaled m-th binomial packet on the m+1 consecutive positions immediately preceding the final two pinned entries. The gap change is its (m+1)-st difference, so it annihilates every moment of degrees 0,…,m. Neither prime list is a consecutive-prime tail.

## Exact witnesses and check

```js
const cases=[{"m":0,"A":[2,3,5,7,179,269,701],"B":[2,3,5,7,181,269,701]},{"m":1,"A":[2,3,5,11,43,167,281],"B":[2,3,5,13,41,167,281]},{"m":2,"A":[2,3,5,7,11,13,59,83,197,223,307],"B":[2,3,5,7,11,13,61,79,199,223,307]},{"m":3,"A":[2,3,5,7,11,41,67,167,181,241,257],"B":[2,3,5,7,11,43,61,173,179,241,257]},{"m":4,"A":[2,3,5,7,431,577,727,769,2141,2393,5171],"B":[2,3,5,7,433,569,739,761,2143,2393,5171]},{"m":5,"A":[2,3,5,461,1181,1277,1459,1543,2383,2437,3011],"B":[2,3,5,463,1171,1297,1439,1553,2381,2437,3011]},{"m":6,"A":[2,3,5,7,11,13,17,19,23,29,2381,2411,7027,9173,11353,12613,19379,19867,32647],"B":[2,3,5,7,11,13,17,19,23,29,2383,2399,7057,9133,11383,12601,19381,19867,32647]},{"m":7,"A":[2,3,5,7,11,13,17,19,23,2081,5821,11117,16139,41263,46091,61283,62983,67843,86369],"B":[2,3,5,7,11,13,17,19,23,2083,5807,11159,16069,41333,46049,61297,62981,67843,86369]}];
const isPrime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
const C=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v;};
for(const {m,A,B} of cases){
 const n=A.length, first=n-m-3;
 if(n!==2**Math.ceil(Math.log2(m+3))+3||!A.concat(B).every(isPrime))throw Error("width or prime");
 const prefix=[];for(let k=2;prefix.length<first;k++)if(isPrime(k))prefix.push(k);
 for(let i=0;i<n;i++){
   if(i&&!(A[i]>A[i-1]&&B[i]>B[i-1]))throw Error("ordering");
   if(i<first&&(A[i]!==prefix[i]||B[i]!==prefix[i]))throw Error("prefix");
   const j=i-first;
   if(B[i]-A[i]!== (j>=0&&j<=m?2*(-1)**j*C(m,j):0))throw Error("packet or endpoint");
 }
 let a=A,b=B;
 while(a.length>1){
   if(a.some((x,i)=>(x-b[i])%2))throw Error("parity");
   const d=a.slice(1).map((x,i)=>x-a[i]), e=b.slice(1).map((x,i)=>x-b[i]);
   if(d.some((x,i)=>Math.sign(x)!==Math.sign(e[i])))throw Error("sign or tie");
   a=d.map(Math.abs);b=e.map(Math.abs);
 }
 if(Math.min(a[0],b[0])!==1||Math.max(a[0],b[0])!==3)throw Error("apex");
}
```

Widths are minimal since the same actual prefix fixes at least the first two primes, and the two terminal pins trigger the integer obstruction. For the search, first choose a prime tuple through the penultimate site with the named packet shifts staying prime. Test the common sign/parity arrays on those old rows. Then invert each potential apex pair (1,3) or (3,1) backward through the two right edges, choosing the same sign at each step; keep coinciding prime terminals. No bound on the least terminal prime is claimed. This approach is the paired counterpart of [finite-difference moment pins](https://github.com/eliottcassidy2000/math/blob/a50ce9a24fac4998f67c0a3f524ef78f24d3bbf4/research/gilbreath-sharp-width-ten-prime-aliases-through-six-gap-moments.md), [left/right orientation marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and [guarded matching on one address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md).
