# Four- and five-gate syndrome collisions on consecutive primes both have sharp span 54

The [formal tensor classification](https://github.com/eliottcassidy2000/math/blob/dbb43e057c00d412be7d7a3a8c029578d83ac3c1/research/gilbreath-pascal-syndrome-tensor-four-five-collisions.md) gives invisible four-sets and five-sets. Both sizes occur on genuine consecutive primes, at a shorter total span than the [strict three-gate example](https://github.com/eliottcassidy2000/math/blob/bdd18546a8a787c9739e170cd3115e5604a660a3/research/gauss-gilbreath-three-gate-collision-sharp-span-sixty.md).

At height five (six prime sites, half-gap depth four), impose all of the following:

1. Both chambers are strict, with no tied comparisons.
2. The two windows have a common span and equal pointwise mod-8 prime marks.
3. There are exactly four, respectively five, different comparison signs; **all** changed gates are individually visible in the first source syndrome.
4. Their full integer source coefficient vectors agree mod 4, but their half-gap apices differ.

The minimum span is **54 for each size**. There are exactly eight unoriented normalized shape pairs at this minimum for four changes, and four for five changes, counting reflected shape pairs separately. Every one is realized by actual consecutive primes. More strongly, for **four of the eight four-change pairs and all four five-change pairs**, the source vectors are identical over the integers, not just mod 4. The two prime inputs change the apex despite having the very same linear source functional on their respective strict chambers. The full source functional is not the input.

| Changed gates | Starts of consecutive windows | Half-gap apices | Equal integer source vectors? |
|---:|---:|---:|:---:|
| 4 | 1427347 / 17277643 | 1 / 5 | yes |
| 4 | 694457 / 11060713 | 5 / 1 | yes |
| 4 | 1087433 / 1019729 | 5 / 1 | yes |
| 4 | 1234819 / 10839107 | 1 / 5 | no |
| 4 | 303593 / 9034393 | 6 / 2 | no |
| 4 | 333233 / 3266113 | 2 / 6 | no |
| 4 | 6524953 / 709769 | 5 / 1 | yes |
| 4 | 6645019 / 8396987 | 5 / 1 | no |
| 5 | 3218737 / 10627033 | 1 / 5 | yes |
| 5 | 4827569 / 1492289 | 5 / 1 | yes |
| 5 | 147689 / 1546873 | 1 / 5 | yes |
| 5 | 6911033 / 1093537 | 5 / 1 | yes |

For example, the five-change starts 147,689 and 1,546,873 have common source vector `(1,−1,−2,4,−3,1)`; their apices are 1 and 5. All four visible gates at height 2 and the height-5 gate switch signs. In the ternary tensor atlas this is a planar five-set. A four-change example with integer vectors equal is the pair 1,427,347 and 17,277,643; both source vectors are `(−1,1,2,−2,−1,1)`.

## Exact lower certificate

Represent each window by the increasing even offsets from its first prime. For a start above 5 the offsets must omit a residue mod 3 and 5. These are the only odd primes small enough that six sites can cover an entire residue field. The first six odd consecutive primes starting at 3 or 5 already have a comparison tie, so they cannot be exceptions.

Enumerate all six-site offset lists of span at most 54. After the wheel and strict-comparison tests there are 2,960. The grouping key is span, the offset residue vector mod 8, and the complete source coefficient vector mod 4. Any qualifying pair must share that key. Match all pairs within each group, then test the number and visibility of changed signs and the unequal exact apex. At height n=5, gate (h,i) is individually visible exactly when i is a binary submask of n−h. The replay has no qualifying pairs below 54. At 54, an actual prime pair for every surviving shape pair is verified by trial division of all intervening integers.

No hypothesis about primes is used. This proves an exact finite-span extremum in the interior, not a claim about the prime-2 wall.

## Replay

```js
const n=5,d=n-1;const G=[];for(let h=2;h<=n;h++)for(let i=0;i<=n-h;i++)G.push([h,i,((i&(n-h))===i)]);
const bits=G.reduce((a,g,k)=>a|((g[2]?1:0)<<k),0);
function fold(A){
 let a=A.slice(1).map((x,i)=>(x-A[i])/2), row=a.map((_,j)=>Array.from({length:n+1},(_,i)=>+(i===j+1)-+(i===j)));
 let S=0,g=0;
 while(a.length>1){const b=[],r=[];for(let j=0;j<a.length-1;j++){const x=a[j+1]-a[j];if(x===0)return null;const z=Math.sign(x);if(z<0)S|=1<<g;g++;
 r.push(row[j+1].map((x,i)=>z*(x-row[j][i])));b.push(Math.abs(x));}a=b;row=r;}
 return {S,coeff:row[0],apex:a[0]};
}
function pop(n){let a=0;while(n){a++;n&=n-1;}return a;}

const P=[3,5,7,11,13,17,19,23,29,31];
function test(A){for(const p of P){if(p>A.length)break;if(new Set(A.map(x=>x%p)).size===p)return false;}return true;}
const groups=new Map, res={};let seen=0;
function rec(A,s){
 if(A.length===6){if(!test(A))return;const r=fold(A);if(!r)return;seen++;
 const key=[s,A.map(x=>x%8).join(''),r.coeff.map(x=>(x%4+4)%4).join('')].join(':');
 let m=groups.get(key);if(!m){m=[];groups.set(key,m);}
 for(const b of m){const f=r.S^b.r.S;if((pop(f)!==4&&pop(f)!==5)||(f&~bits)||r.apex===b.r.apex)continue;
  let L=res[s]??=[];res[s]=L;L.push({k:pop(f),A,B:b.A,r,old:b.r,flip:G.filter((_,i)=>(f>>i)&1).map(x=>x.slice(0,2))});}
 m.push({A,r});return;}
 for(let x=s+2;x+2*(5-A.length)<=54;x+=2)rec([...A,x],x);
}
rec([0],0);if(seen!==2960||Object.keys(res).join()!=='54'||res[54].filter(x=>x.k===4).length!==8||res[54].filter(x=>x.k===5).length!==4)throw Error('shape census');
const witness=[[4,[1427347,17277643],[0,12,36,42,52,54],[0,4,28,34,36,54]],[4,[694457,11060713],[0,14,24,26,30,54],[0,6,24,34,46,54]],[4,[1087433,1019729],[0,18,20,26,50,54],[0,2,12,18,42,54]],[4,[1234819,10839107],[0,18,22,24,34,54],[0,2,14,24,26,54]],[4,[303593,9034393],[0,20,24,26,50,54],[0,4,16,18,34,54]],[4,[333233,3266113],[0,20,36,38,50,54],[0,4,28,30,34,54]],[4,[6524953,709769],[0,24,28,30,40,54],[0,8,20,30,48,54]],[4,[6645019,8396987],[0,28,30,40,52,54],[0,20,30,32,36,54]],[5,[3218737,10627033],[0,12,30,36,40,54],[0,4,6,36,40,54]],[5,[4827569,1492289],[0,14,18,48,50,54],[0,14,18,24,42,54]],[5,[147689,1546873],[0,14,20,38,50,54],[0,6,28,30,34,54]],[5,[6911033,1093537],[0,20,24,26,48,54],[0,4,16,34,40,54]]];
function isPrime(x){if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;}
for(const [k,[a,b],A,B] of witness){
 if(a%8!==b%8||!res[54].some(q=>q.k===k&&q.A.join()===A.join()&&q.B.join()===B.join()))throw Error("shape");
 for(const [x,S] of [[a,A],[b,B]]){const T=[];for(let p=x;p<=x+54;p++)if(isPrime(p))T.push(p-x);if(T.join()!==S.join())throw Error("primes");}
}
```

## Every formal support at this height has an actual, globally shortest realization

The preceding span-54 minimum allowed the changed support to vary. Holding it fixed, all nine formal crosses and all nine formal planar five-sets at height five occur on actual strict prime windows, with exact global minimum spans below. The definition is unchanged: matching span and pointwise mod-8 marks, no ties, individually visible changed gates, equal source vectors mod 4, and different apices.

The four-change spans are **54×6, 60×3**. The five-change spans are **54×3, 58×4, 60×2**. Every minimum is achieved at the displayed two starts, and every interval has been trial-divided.

| Changes | Exact support (height,column) | Minimum span | Start A | Start B |
|---:|---|---:|---:|---:|
| 4 | (2,0) (2,1) (3,2) (5,0) | 54 | 1087433 | 1019729 |
| 4 | (2,0) (2,2) (4,1) (5,0) | 54 | 1234819 | 10839107 |
| 4 | (2,0) (2,3) (3,0) (4,1) | 54 | 694457 | 11060713 |
| 4 | (2,0) (2,3) (3,2) (4,0) | 54 | 333233 | 3266113 |
| 4 | (2,1) (2,3) (4,0) (5,0) | 54 | 2840209 | 76087337 |
| 4 | (2,2) (2,3) (3,0) (5,0) | 54 | 8636857 | 46851193 |
| 4 | (2,1) (2,2) (3,0) (4,0) | 60 | 59988217 | 5820473 |
| 4 | (2,1) (2,2) (3,2) (4,1) | 60 | 1741409 | 47102201 |
| 4 | (3,0) (3,2) (4,0) (4,1) | 60 | 4152937 | 2047553 |
| 5 | (2,0) (2,1) (2,2) (2,3) (5,0) | 54 | 147689 | 1546873 |
| 5 | (2,0) (2,1) (3,2) (4,0) (4,1) | 54 | 3218737 | 10627033 |
| 5 | (2,2) (2,3) (3,0) (4,0) (4,1) | 54 | 4827569 | 1492289 |
| 5 | (2,0) (2,2) (3,0) (3,2) (4,1) | 58 | 20784529 | 6389473 |
| 5 | (2,1) (2,2) (3,0) (4,1) (5,0) | 58 | 1085809 | 2592673 |
| 5 | (2,1) (2,2) (3,2) (4,0) (5,0) | 58 | 76581793 | 8477449 |
| 5 | (2,1) (2,3) (3,0) (3,2) (4,0) | 58 | 17541913 | 1465129 |
| 5 | (2,0) (2,3) (3,0) (4,0) (5,0) | 60 | 5481473 | 8605169 |
| 5 | (2,0) (2,3) (3,2) (4,1) (5,0) | 60 | 526441 | 3708889 |

The lower certificate repeats the strict six-site shape search up to span 60, recording the first span for each support. The 18 distinct supports exhaust the formal lists at k=2. Starts 3 and 5 fail strictness, as above.

```js
const n=5,d=n-1;const G=[];for(let h=2;h<=n;h++)for(let i=0;i<=n-h;i++)G.push([h,i,((i&(n-h))===i)]);
const bits=G.reduce((a,g,k)=>a|((g[2]?1:0)<<k),0);
function fold(A){
 let a=A.slice(1).map((x,i)=>(x-A[i])/2), row=a.map((_,j)=>Array.from({length:n+1},(_,i)=>+(i===j+1)-+(i===j)));
 let S=0,g=0;
 while(a.length>1){const b=[],r=[];for(let j=0;j<a.length-1;j++){const x=a[j+1]-a[j];if(x===0)return null;const z=Math.sign(x);if(z<0)S|=1<<g;g++;
 r.push(row[j+1].map((x,i)=>z*(x-row[j][i])));b.push(Math.abs(x));}a=b;row=r;}
 return {S,coeff:row[0],apex:a[0]};
}
function pop(n){let a=0;while(n){a++;n&=n-1;}return a;}

const P=[3,5,7,11,13,17,19,23,29,31];
function test(A){for(const p of P){if(p>A.length)break;if(new Set(A.map(x=>x%p)).size===p)return false;}return true;}
const groups=new Map, res={};let seen=0;
function rec(A,s){
 if(A.length===6){if(!test(A))return;const r=fold(A);if(!r)return;seen++;
 const key=[s,A.map(x=>x%8).join(''),r.coeff.map(x=>(x%4+4)%4).join('')].join(':');
 let m=groups.get(key);if(!m){m=[];groups.set(key,m);}
 for(const b of m){const f=r.S^b.r.S;if((pop(f)!==4&&pop(f)!==5)||(f&~bits)||r.apex===b.r.apex)continue;
  let L=res[s]??=[];res[s]=L;L.push({A,B:b.A,r,old:b.r,flip:G.filter((_,i)=>(f>>i)&1).map(x=>x.slice(0,2))});}
 m.push({A,r});return;}
 for(let x=s+2;x+2*(5-A.length)<=60;x+=2)rec([...A,x],x);
}
rec([0],0);
const primeWitnesses=[[[[2,0],[2,1],[3,2],[4,0],[4,1]],54,3218737,10627033,[0,12,30,36,40,54],[0,4,6,36,40,54]],[[[2,2],[2,3],[3,0],[5,0]],54,8636857,46851193,[0,12,36,42,52,54],[0,4,28,34,36,54]],[[[2,2],[2,3],[3,0],[4,0],[4,1]],54,4827569,1492289,[0,14,18,48,50,54],[0,14,18,24,42,54]],[[[2,0],[2,1],[2,2],[2,3],[5,0]],54,147689,1546873,[0,14,20,38,50,54],[0,6,28,30,34,54]],[[[2,0],[2,3],[3,0],[4,1]],54,694457,11060713,[0,14,24,26,30,54],[0,6,24,34,46,54]],[[[2,0],[2,1],[3,2],[5,0]],54,1087433,1019729,[0,18,20,26,50,54],[0,2,12,18,42,54]],[[[2,0],[2,2],[4,1],[5,0]],54,1234819,10839107,[0,18,22,24,34,54],[0,2,14,24,26,54]],[[[2,0],[2,3],[3,2],[4,0]],54,333233,3266113,[0,20,36,38,50,54],[0,4,28,30,34,54]],[[[2,1],[2,3],[4,0],[5,0]],54,2840209,76087337,[0,28,30,40,52,54],[0,20,30,32,36,54]],[[[2,1],[2,2],[3,2],[4,0],[5,0]],58,76581793,8477449,[0,4,10,36,40,58],[0,4,10,12,24,58]],[[[2,1],[2,2],[3,0],[4,1],[5,0]],58,1085809,2592673,[0,4,18,48,54,58],[0,4,18,24,46,58]],[[[2,1],[2,3],[3,0],[3,2],[4,0]],58,17541913,1465129,[0,4,28,34,36,58],[0,4,12,42,52,58]],[[[2,0],[2,2],[3,0],[3,2],[4,1]],58,20784529,6389473,[0,22,24,30,54,58],[0,6,16,46,54,58]],[[[3,0],[3,2],[4,0],[4,1]],60,4152937,2047553,[0,6,22,34,52,60],[0,6,14,18,44,60]],[[[2,0],[2,3],[3,2],[4,1],[5,0]],60,526441,3708889,[0,12,18,42,58,60],[0,4,10,34,42,60]],[[[2,1],[2,2],[3,0],[4,0]],60,59988217,5820473,[0,16,22,24,34,60],[0,8,14,24,26,60]],[[[2,0],[2,3],[3,0],[4,0],[5,0]],60,5481473,8605169,[0,18,26,50,56,60],[0,2,18,42,48,60]],[[[2,1],[2,2],[3,2],[4,1]],60,1741409,47102201,[0,18,38,42,50,60],[0,2,6,18,26,60]]];
const minima=new Map;
for(const [s,L] of Object.entries(res))for(const r of L) {
 const key=JSON.stringify(r.flip);
 minima.set(key,Math.min(Number(s),minima.get(key)??Infinity));
}
if(minima.size!==18)throw Error("wrong support count");
function isPrime(x){if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;}
for(const [G,s,p,q,A,B] of primeWitnesses){
 if(minima.get(JSON.stringify(G))!==s||p%8!==q%8)throw Error("minimum or marks");
 if(!res[s].some(r=>JSON.stringify(r.flip)===JSON.stringify(G)&&r.A.join()===A.join()&&r.B.join()===B.join()))throw Error("shape");
 for(const [x,W] of [[p,A],[q,B]]){const o=[];for(let t=x;t<=x+s;t++)if(isPrime(t))o.push(t-x);if(o.join()!==W.join())throw Error("prime list");}
}
```
