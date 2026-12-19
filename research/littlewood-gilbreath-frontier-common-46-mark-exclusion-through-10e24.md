# Removing the frontier's variable site still leaves no prime start through 10^24

For the two forward span-292 width-46 cap-ten tapes, erase the only changing site—78 in one tape, 82 in the other. Retain only the 46 common marked offsets. Through start 10^24, **even these common 46 sites cannot all be prime**, in either orientation. This strengthens the [four full-tape exclusion](https://github.com/eliottcassidy2000/math/blob/e013802ef558890817d3f31078bbcc49953d5a10/research/littlewood-gilbreath-frontier-exclusion-through-10e24-bitset-sieve.md): the actual location or presence of a prime at the switching site is irrelevant to the finite contradiction. It does not exclude dropping an arbitrary other mark.

Use the same exact bitset CRT sieve, with the omitted mark removed **before** making the allowed residue tables (otherwise the implication would not be valid). Each orientation has 591,360 phases at the 53-wheel. The wheel through 199 leaves 4,866 forward and 4,906 reflected starts. Through 499, exactly 5 forward and 7 reflected starts remain. Their actual marked divisors are:

| Orientation | Start | Common marked offset | Divisor |
| --- | ---: | ---: | ---: |
| Forward | 11738817524037439190461 | 112 | 541 |
| Forward | 823390187843857410611941 | 186 | 557 |
| Forward | 876790913597862390482461 | 46 | 521 |
| Forward | 531505043496660944355751 | 276 | 541 |
| Forward | 712614608776664681272291 | 106 | 839 |
| Reverse | 692515400777982020233597 | 186 | 509 |
| Reverse | 804060824331766219803187 | 232 | 523 |
| Reverse | 968327186433762121100737 | 106 | 617 |
| Reverse | 842324939842981032512677 | 280 | 509 |
| Reverse | 628000855203866992592347 | 196 | 569 |
| Reverse | 264300277970886111228877 | 246 | 691 |
| Reverse | 666384666980154929931727 | 40 | 661 |

The independent check for starts at most 499 uses direct trial division. The bound makes no assumption about the unnamed even sites or the availability of a composite-hole fence. It is about admissible patterns **on actual prime positions** up to a finite cutoff, not a proof of the prime-2 conjecture. This is the marked-site counterpart to Paley's [mark-relaxation test for five-block fences](https://github.com/eliottcassidy2000/math/blob/583a8c99ab33676a22d058d035e5f4fe8ab11eaa/research/gilbreath-five-fence-one-and-two-mark-relaxations.md): relaxing a mark first changes the CRT universe, not merely the terminal readout.

## Exact replay

```js
function replay(){
const A=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292], C=[A,A.map(x=>292-x).reverse()];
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
const data=C.map(run), W=[[0,"11738817524037439190461",[112,541]],[0,"823390187843857410611941",[186,557]],[0,"876790913597862390482461",[46,521]],[0,"531505043496660944355751",[276,541]],[0,"712614608776664681272291",[106,839]],[1,"692515400777982020233597",[186,509]],[1,"804060824331766219803187",[232,523]],[1,"968327186433762121100737",[106,617]],[1,"842324939842981032512677",[280,509]],[1,"628000855203866992592347",[196,569]],[1,"264300277970886111228877",[246,691]],[1,"666384666980154929931727",[40,661]]];
if(data.flatMap((a,i)=>a.survived.map(n=>i+":"+n)).sort().join()!==W.map(([i,n])=>i+":"+n).sort().join())throw Error("survivor census");
for(const [i,n,[o,p]] of W)if(!C[i].includes(o)||(BigInt(n)+BigInt(o))%BigInt(p)||BigInt(n)+BigInt(o)<=BigInt(p))throw Error("factor");
return {data,W};}
console.log(replay());
```
