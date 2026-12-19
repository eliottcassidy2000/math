# The 52-gap two-ten ceiling is not attained through 10^20

[Erdős's wheel classification](https://github.com/eliottcassidy2000/math/blob/6e2be71b7717ab355401e7c973ff40ba26f0ebdd/research/gilbreath-two-gap-ten-reset-window-length-52.md) permits six shapes for a 52-gap window above 31 with all gaps <=10 and at most two tens in each block of 25 gaps. Independently reproduced the six shapes by the endpoint-preserving deletion replay in that note. In actual primes, **no such window starts at or below 10^20**; the finite upper bound is therefore 51 gaps. This does not assert that 51 is attained, and the six 52-gap shapes remain admissible.

## Finite certificate

For each shape T, with initial residue s mod 9,699,690, combine the allowed residues at 23,29,31,37,41,43 by CRT. This gives the following counts. The residue modulus is 13,082,761,331,670,030. Every listed start is >131, since the smallest initial wheel residue is 321931. Therefore a divisibility hit through 131 always identifies a genuine composite marked term. In fact no shape has all marked terms prime through the stated range, so the finite conclusion does not need interloper tests.

| Initial residue | CRT classes | Starts tested | Largest least killing prime |
|---:|---:|---:|---:|
| 321931 | 288 | 2201382 | 131 |
| 321931 | 100 | 764361 | 103 |
| 321931 | 120 | 917235 | 101 |
| 9377471 | 120 | 917240 | 103 |
| 9377471 | 100 | 764369 | 109 |
| 9377471 | 288 | 2201369 | 107 |

All 7,765,956 shape/start pairs fail. Prime 131 is necessary **for this ordered-divisibility cutoff**: the first shape with start 41231975530713649291 survives every smaller prime, and its marked offset 150 is divisible by 131, i.e. 131 divides 41231975530713649441. This is a marked composite witness, not a consecutive-prime window.

```js
const shapes=[
[321931,[0,10,12,16,18,22,30,36,42,46,52,58,60,70,78,82,88,96,102,106,108,112,120,126,130,136,142,148,150,156,162,166,172,180,186,190,192,198,208,210,220,228,232,238,246,250,256,262,268,276,280,282,288]],
[321931,[0,10,12,16,18,22,30,36,42,46,52,58,60,70,78,82,88,96,102,106,108,112,120,126,130,136,142,148,150,156,162,166,172,180,186,192,198,208,210,220,228,232,238,240,246,250,256,262,268,276,280,282,288]],
[321931,[0,10,12,16,18,22,30,36,42,46,52,58,60,70,78,82,88,96,102,108,112,120,126,130,136,142,148,150,156,162,166,172,180,186,190,192,198,208,210,220,228,232,238,240,246,250,256,262,268,276,280,282,288]],
[9377471,[0,6,8,12,20,26,32,38,42,48,50,56,60,68,78,80,90,96,98,102,108,116,122,126,132,138,140,146,152,158,162,168,176,180,186,192,200,206,210,218,228,230,236,242,246,252,258,266,270,272,276,278,288]],
[9377471,[0,6,8,12,20,26,32,38,42,48,50,56,60,68,78,80,90,96,102,108,116,122,126,132,138,140,146,152,158,162,168,176,180,182,186,192,200,206,210,218,228,230,236,242,246,252,258,266,270,272,276,278,288]],
[9377471,[0,6,8,12,20,26,32,38,42,50,56,60,68,78,80,90,96,98,102,108,116,122,126,132,138,140,146,152,158,162,168,176,180,182,186,192,200,206,210,218,228,230,236,242,246,252,258,266,270,272,276,278,288]]
];
const X=10n**20n, wheel=9699690n;
const primes=[];
for(let p=2;p<=131;p++)if(primes.every(q=>q*q>p||p%q))primes.push(p);
for(const [s,T] of shapes){
 const bans=new Map(primes.filter(p=>p>19).map(p=>{
   const a=new Uint8Array(p);for(const j of T)a[(p-j%p)%p]=1;return [p,a];
 }));
 let R=[BigInt(s)],M=wheel;
 for(const p of [23,29,31,37,41,43]){
   const q=BigInt(p),step=Number(M%q),next=[];
   for(const r of R){
     let t=Number(r%q);
     for(let j=0;j<p;j++,t=(t+step)%p)if(!bans.get(p)[t])next.push(r+BigInt(j)*M);
   }
   R=next;M*=q;
 }
 const tests=primes.filter(p=>p>43).map(p=>[p,BigInt(p),bans.get(p)]);
 let n=0,peak=0;
 for(const r of R)for(let j=r;j<=X;j+=M){
   n++;let hit=0;
   for(const [p,q,a] of tests)if(a[Number(j%q)]){hit=p;break;}
   if(!hit)throw Error("survivor "+j);
   peak=Math.max(peak,hit);
 }
 console.log(s,R.length,n,peak);
}
```

This checks the length of a bounded-gap window, separately from the depth at which its integer difference rows turn binary. It is not a bound on all prime windows, a contradiction to Dickson, or a proof of Gilbreath.
