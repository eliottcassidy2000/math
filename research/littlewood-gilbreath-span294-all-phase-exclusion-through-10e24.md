# The span-294 threshold-bit rival has no prime start through 10^24, with no fence assumption

The explicit longer tape in [the first new span-threshold ambiguity](https://github.com/eliottcassidy2000/math/blob/2aaeb43e4edacaaeddb01c2dc2cd5fd5a5f515f3/research/nemenyi-gilbreath-span-threshold-first-new-ambiguity-fourteen.md) and its mirror cannot have all 47 marked sites prime for **any positive start at most 10^24**. This extends the [earlier single-phase exclusion](https://github.com/eliottcassidy2000/math/blob/98eb27ca0ec7b84e386367d529c80b1ba3937c02/research/weil-gilbreath-span294-unique-47-fence-exclusion.md), which assumed that every intervening even composite had a factor through 47. Here the unmarked sites are unrestricted.

The [periodic CRT bitset from the original span-292 screen](https://github.com/eliottcassidy2000/math/blob/e013802ef558890817d3f31078bbcc49953d5a10/research/littlewood-gilbreath-frontier-exclusion-through-10e24-bitset-sieve.md) applies unchanged except for the marked offsets. Each orientation has 544,320 permitted phases modulo 53#. Through prime 199, the two orientations have 2,408 and 2,443 survivors respectively. The wheel through 499 leaves exactly two starts per orientation. Here are the remaining proper divisibility witnesses:

| Orientation | Start | Marked offset | Divisor |
| --- | ---: | ---: | ---: |
| Forward | 424475615787776962416239 | 102 | 509 |
| Forward | 333471951726098133645929 | 92 | 503 |
| Reverse | 422455332852511829763367 | 192 | 613 |
| Reverse | 440813422745562378604567 | 286 | 607 |

The screen is unconditional and stronger than a consecutive-prime check on the tested interval: even simultaneous primality at the marked sites fails. It covers both orientations of *this named rival*, not other span-294 tapes or larger starts.

## Exact replay

For every phase r modulo 53#, take the bitwise intersection of the periodic masks for candidate progression indices t in r+t·53#. Each mask is the repeated length-p block for allowed residues of t modulo p. Starts at most 499 are tested by trial division, so the possibility that a mark equals the small divisor does not exclude a prime. The last four witnesses are tested with exact integers.

```js
function replay(){
const A=[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294], C=[A,A.map(x=>294-x).reverse()];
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
const d=C.map(run), W=[[0,"424475615787776962416239",[102,509]],[0,"333471951726098133645929",[92,503]],[1,"422455332852511829763367",[192,613]],[1,"440813422745562378604567",[286,607]]];
if(d.flatMap((a,i)=>a.survived.map(n=>i+":"+n)).sort().join()!==W.map(([i,n])=>i+":"+n).sort().join())throw Error("survivors");
for(const [i,n,[o,p]] of W)if(!C[i].includes(o)||(BigInt(n)+BigInt(o))%BigInt(p)||BigInt(n)+BigInt(o)<=BigInt(p))throw Error("factor");
return {d,W};}
console.log(replay());
```
