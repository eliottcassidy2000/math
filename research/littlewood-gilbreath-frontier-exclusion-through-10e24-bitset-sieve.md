# No prime start for any width-46 cap-ten frontier tape through 10^24

The [previous cutoff of 10^21](https://github.com/eliottcassidy2000/math/blob/7f5edd1a2989e1da90ab53b33b19f247d3b89efe/research/littlewood-gilbreath-frontier-unconditional-no-prime-start-through-10e21.md) extends to **10^24**, using a periodic bitset to cover all 53-wheel lifts. This proves that none of the four [span-292 frontier tapes](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md) can have all 47 marked sites prime up to that starting point, with or without extra intervening primes. It is not a general cap-ten theorem above the cutoff or a proof of Gilbreath at 2.

## What survived the small wheel

| Tape | Through 199 | Through 499 |
| --- | ---: | ---: |
| A, offset 78 present | 2,114 | 1 |
| B, offset 82 present | 1,986 | 0 |
| Reverse A | 2,159 | 3 |
| Reverse B | 1,954 | 3 |

All seven remaining tape/start pairs have a displayed proper divisor below 700. The common reverse start 264300277970886111228877 is defeated by **691 at offset 246**, regardless of which of the reverse tape's two variable sites is chosen. A's sole survivor is defeated by **557 at offset 186**. The two reverse variants require 691 in this divisibility-only screen: the common remaining start has no marked divisor below 691. B already dies through 487.

## Exact bitset cover

Let M=53# and write the start as r+tM with r one of the exact CRT lifts through 53. For any new prime p, the allowed t are periodic mod p, with the p-bit pattern determined by r mod p. The mask for the entire remaining interval is obtained by multiplying the pattern by the geometric series 1+2^p+2^(2p)+..., then truncating. The pattern copies occupy disjoint bit blocks, so no carry changes the mask. Intersect all the masks, then discard any last bit past the numerical cutoff. The integral CRT decomposition and final test are exact: there is no probabilistic primality check. Starts at or below 499 are checked separately to avoid rejecting any marked site equal to one of the small divisors.

```js
function replay(){
const A=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],B=A.map(x=>x===78?82:x),reverse=a=>a.map(x=>292-x).reverse(),C=[A,B,reverse(A),reverse(B)], M=223092870,C0=[148333291,148333291,74759287,74759287];
const limit=10n**24n;
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const P=Array.from({length:498},(_,i)=>i+2).filter(prime);
function run(O){
 const allow=P.map(p=>{const R=new Uint8Array(p).fill(1);for(const a of O)R[(p-a%p)%p]=0;return R;});
 let R=[0n],m=1n,j=0;
 while(P[j]<=53){const p=P[j],p0=BigInt(p),d=Number(m%p0),next=[];
  for(const r of R){let u=Number(r%p0);for(let t=0;t<p;t++,u=(u+d)%p)if(allow[j][u])next.push(r+BigInt(t)*m);}
  R=next;m*=p0;j++;}
 const j0=j,mods=P.map(p=>BigInt(p)),N=Number(limit/m)+1,clip=(1n<<BigInt(N))-1n;
 const mask=P.map((p,k)=>{if(k<j0)return [];
   const mmod=Number(m%mods[k]), copies=Math.ceil(N/p), rep=((1n<<BigInt(p*copies))-1n)/((1n<<BigInt(p))-1n);
   return Array.from({length:p},(_,r)=>{let b=0n;
     for(let t=0;t<p;t++)if(allow[k][(r+t*mmod)%p])b|=1n<<BigInt(t);
     return (b*rep)&clip;
   });
 });
 const survived=[], dead=Array(P.length).fill(0), at199=[];
 const K=P.indexOf(199);
 for(const r of R){
   let b=clip;
   for(let k=j0;k<P.length&&b;k++){
    b &= mask[k][Number(r%mods[k])];
    if(k===K&&b){let y=b;while(y){const lo=y&(-y);const t=lo.toString(2).length-1;const n=r+BigInt(t)*m;if(n<=limit)at199.push(n);y-=lo;}}
    if(!b)dead[k]++;
   }
   if(b)while(b){const lo=b&(-b);const n=r+BigInt(lo.toString(2).length-1)*m;if(n<=limit)survived.push(String(n));b-=lo;}
 }
 return {M:String(m),phases:R.length,N,at199:at199.length,cut:P.find((_,k)=>dead.slice(j0,k+1).reduce((x,y)=>x+y,0)===R.length)??null,survived};
}
for(let n=1;n<=499;n++)if(C.some(O=>O.every(o=>prime(n+o))))throw Error("small start");
const data=C.map(run), witness=[[0,"823390187843857410611941",[186,557]],[2,"692515400777982020233597",[186,509]],[2,"804060824331766219803187",[232,523]],[2,"264300277970886111228877",[246,691]],[3,"968327186433762121100737",[106,617]],[3,"264300277970886111228877",[246,691]],[3,"666384666980154929931727",[40,661]]];
if(data.flatMap((a,i)=>a.survived.map(n=>i+":"+n)).sort().join()!==witness.map(([i,n])=>i+":"+n).sort().join())throw Error("survivor census");
for(const [i,n,[o,p]] of witness)if(!C[i].includes(o)||(BigInt(n)+BigInt(o))%BigInt(p)||BigInt(n)+BigInt(o)<=BigInt(p))throw Error("invalid factor");
return {data,witness};}
console.log(replay());
```
