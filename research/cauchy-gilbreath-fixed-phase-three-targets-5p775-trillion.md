# Three fixed-phase completion targets through 5.775 trillion

The [actual mixed-phase theta board](https://github.com/eliottcassidy2000/math/blob/f59e89aedc244bce431c21b9cc8304fb994b1abd/research/nemenyi-gilbreath-actual-prime-theta-board-three-torsion.md) already realizes order-three torsion with actual consecutive prime blocks. The common phase 271 modulo 2310 remains a different question. From the [two-tape target](https://github.com/eliottcassidy2000/math/blob/bbc279acbfbf71659177b2200967bf6541fd2df4/research/littlewood-gilbreath-actual-crown-board-two-missing-torsion-tapes.md) and the [additional shortest completion](https://github.com/eliottcassidy2000/math/blob/cc29645527fa53301d673d7a7df2955ad7d9b816/research/lagrange-gilbreath-cap-six-one-trillion-prime-crown-frontier.md), I scanned all three named tapes in that fixed phase for j=200,000,000 through 2,499,999,999, root 271+2310j.

No exact consecutive hit. There are five template-root incidences with all retained positions prime, at four roots:

| Tape | Root | Additional prime offsets |
|---|---:|---|
| 3263453436 | 2,791,597,806,961 | +42 |
| 3263453436 | 3,248,977,451,221 | +12, +40, +42 |
| 3263615436 | 3,248,977,451,221 | +12, +36, +46 |
| 3245453436 | 634,428,515,761 | +40 |
| 3245453436 | 3,811,153,467,931 | +76 |

At 3,248,977,451,221 *both* original target templates occur as subsequences of the same prime block. Their retained union is missing the extra prime at +12, and the literal fourth difference row is not their common word. Here are the all-integer trial-division replays of the four actual full blocks, sorted by root (root, half-gaps, fourth row):
     
    634428515761  32454233436  1010011
    2791597806961  32634323436  1120002
    3248977451221  3215342123436  201011002
    3811153467931  32454534351  1111100

## Complete targeted replay

The CRT wheel is a wheel on the root index j, not on the absolute prime. Take all allowed root indices modulo 13·17·19·23·29·31, then lift into the data interval and test the rest of the small-prime sieve. These filters never discard a retained prime because all screened numbers exceed 1000. The Fermat test is used only to reject. Exact division by the sieve's complete prime list up to the square root certifies all surviving sites. For every retained hit, the original scan tests all wheel-permitted positions for extra primes; an independent loop tested *every* integer in each interval with ordinary trial division. This result only excludes the three specified words in this finite range and does not rule out a different fixed-phase completion.

```js
const solve=(lo,hi)=>{
const B=271,M=2310, words=["3263453436","3263615436","3245453436"], targets=words.map(w=>Array.from(w).reduce((s,g)=>s.concat(s.at(-1)+2*Number(g)),[0]));
const cap=Math.floor(Math.sqrt(B+M*(hi-1)+78)),sp=new Uint8Array(cap+1),pr=[];
for(let j=2;j<=cap;j++)if(!sp[j]){pr.push(j);if(j*j<=cap)for(let k=j*j;k<=cap;k+=j)sp[k]=1;}
const rr=[];
function pp(x){const n=BigInt(x);let b=2n,a=1n,k=n-1n;for(;k;k>>=1n,b=b*b%n)if(k&1n)a=a*b%n;return a===1n;}
function prime(x){for(const p of pr){if(p*p>x)return true;if(x%p===0)return false;}return true;}
for(let t=0;t<targets.length;t++){const S=targets[t], all=[];
for(const p of pr){if(p<13)continue;if(p>1000)break;let inv=1;while(inv*M%p!==1)inv++;const mask=new Uint8Array(p);for(const a of S)mask[(p-(B+a)%p)*inv%p]=1;all.push([p,mask]);}
let base=1,L=[0];for(const [p,mask] of all){if(p>31)break;const X=[];for(let i=0;i<p;i++)for(const j of L){const h=j+base*i;if(!mask[h%p])X.push(h);}base*=p;L=X;}
const tests=all.filter(x=>x[0]>31), stats=[0,0,0],hits=[];
for(let off=Math.floor(lo/base)*base;off<hi;off+=base)outer:for(const a of L){const j=off+a;if(j<lo)continue;if(j>=hi)break;stats[0]++;for(const [p,m] of tests)if(m[j%p])continue outer;stats[1]++;let x=B+M*j;for(const s of S)if(!pp(x+s))continue outer;stats[2]++;for(const s of S)if(!prime(x+s))continue outer;const extra=[];for(let g=0;g<=78;g+=2)if(!S.includes(g)&&[3,5,7,11].every(p=>(x+g)%p)&&prime(x+g))extra.push(g);hits.push({x,j,extra});}
rr.push({word:words[t],S,base,residues:L.length,stats,hits});}
return {lo,hi,rr};
};
const r=solve(200000000,2500000000);
const expected=[[46729801,29287,2],[54549732,34158,1],[48064901,30008,2]];
if(JSON.stringify(r.rr.map(t=>t.stats))!==JSON.stringify(expected))throw Error("filter counts");
const matches=[[{"x":2791597806961,"j":1208483899,"extra":[42]},{"x":3248977451221,"j":1406483745,"extra":[12,40,42]}],[{"x":3248977451221,"j":1406483745,"extra":[12,36,46]}],[{"x":634428515761,"j":274644379,"extra":[40]},{"x":3811153467931,"j":1649849986,"extra":[76]}]];
if(JSON.stringify(r.rr.map(t=>t.hits))!==JSON.stringify(matches))throw Error("template matches");
```
