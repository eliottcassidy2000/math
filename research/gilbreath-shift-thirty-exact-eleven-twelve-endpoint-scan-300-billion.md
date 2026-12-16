# Exhaustive shift-30 prime-tuple scan below 300,300,030,030

Extending the [short-stride twelve-mark scan](https://github.com/eliottcassidy2000/abstract-structures/blob/97694e1e601412cd68399ed263cb516c34098f7f/abstract-concepts/gilbreath-shift-thirty-first-prime-endpoint-tuples-and-interior-obstructions.md), I tested every positive start less than **300,300,030,030**, screening the first eleven marks and then reading the optional twelfth. There are **eleven starts** at which all eleven marks are prime, including **four** at which the twelfth is also prime. None realizes consecutive prime gaps, even on the eleven-mark window. The least extra count on that window is 20; with all twelve marks it is 23 on the full window.

| Start | Twelfth mark prime? | Extras before 670 | Extras before 730 |
|--:|:-:|--:|--:|
| 476,684,419 | yes | 25 | 25 |
| 2,076,675,049 | no | 31 | 33 |
| 12,358,070,173 | no | 30 | 33 |
| 13,768,675,369 | yes | 27 | 29 |
| 34,457,342,473 | no | 27 | 30 |
| 36,045,725,983 | no | 22 | 23 |
| 80,826,121,279 | no | 20 | 21 |
| 136,206,964,909 | yes | 22 | 23 |
| 152,444,302,333 | no | 23 | 27 |
| 237,069,151,873 | no | 25 | 26 |
| 282,895,404,079 | yes | 26 | 30 |

The two new twelve-mark hits are 136,206,964,909 and 282,895,404,079. Their existence concerns marked endpoints only. The four-hit list contains both previous hits in the old range. The least start with all eleven marked endpoints prime is also the least with all twelve, 476,684,419.

## Replay and coverage

Offsets are 0,60,124,198,274,334,430,490,550,610,670,730. The first 30,029 positive starts are tested directly (1 cannot pass). At larger starts all primes through 1,000 are smaller than the candidate endpoints. Each viable start has a unique residue among the 40 legal eleven-mark classes mod 30,030 and a quotient from 1 to 10,000,000. Screen quotient residues mod 17·19·23 first, then the other primes through 1,000. Exactly 22,052 candidates survive these filters in the large-start window; ordinary trial division by the precomputed primes through the required square root decides every candidate. No probable-primality assumption is used.

A separate direct trial-division check, using every odd trial divisor rather than the sieve's prime list, gives these full-window extra offsets for the two closest runs:
```
80826121279: 10, 18, 28, 30, 82, 88, 102, 144, 184, 268, 364, 414, 418, 432, 442, 444, 520, 562, 642, 648, 690
136206964909: 58, 64, 120, 138, 144, 184, 252, 288, 312, 324, 390, 400, 402, 408, 420, 444, 514, 592, 600, 604, 624, 658, 712
```
The first of those starts has S+730 composite; its extras before 670 number twenty. The practical comparison is with the [partial-wheel eleven-mark near miss](https://github.com/eliottcassidy2000/math/blob/d9f493ffd772844508da59989bfe779d84e96d95/research/gilbreath-shift-thirty-partial-wheel-first-eleven-screen.md), which reported only ten extras in a much larger-start search. An exhaustive low-start cutoff and a targeted high-start wheel measure different things.

```js
const E=[0,60,124,198,274,334,430,490,550,610,670],M=30030,T=10000000,L=M*(T+1);
const P=[],z=new Uint8Array(Math.ceil(Math.sqrt(L+730))+1);
for(let p=2;p<z.length;p++)if(!z[p]){P.push(p);for(let j=p*p;j<z.length;j+=p)z[j]=1;}
const mask=p=>{let a=new Uint8Array(p);for(let e of E)a[(p-e%p)%p]=1;return a;};
const rows=[], D=P.filter(p=>p<=13).map(p=>[p,mask(p)]);
for(let r=1;r<M;r+=2)if(D.every(([p,f])=>!f[r%p]))rows.push(r);
if(rows.length!==40)throw Error("wheel");
function ip(n){if(n<2)return false;for(const p of P){if(p*p>n)return true;if(n%p===0)return n===p;}return true}
const hits=[];
function rec(n){if(!E.every(e=>ip(n+e)))return;let extra=[];for(let e=1;e<730;e++)if(!E.includes(e)&&ip(n+e))extra.push(e);hits.push([n,ip(n+730),extra.filter(e=>e<670).length,extra.length]);}
for(let n=2;n<M;n++)rec(n);
const U=P.filter(p=>p>23&&p<=1000).map(p=>[p,mask(p)]),small=[17,19,23].map(p=>[p,mask(p)]),W=17*19*23;
let survivors=0;
for(const r of rows){
 const ri=[];
 for(let j=0;j<W;j++)if(small.every(([p,f])=>!f[(r+M*j)%p]))ri.push(j);
 for(let b=0;b<=T;b+=W)for(const j of ri){
  const k=b+j;if(!k||k>T)continue;
  const n=r+M*k;let pass=true;
  for(const [p,f] of U)if(f[n%p]){pass=false;break;}
  if(pass){survivors++;rec(n);}
 }
}
hits.sort((x,y)=>x[0]-y[0]);console.log({T,L,survivors,hits});
```
