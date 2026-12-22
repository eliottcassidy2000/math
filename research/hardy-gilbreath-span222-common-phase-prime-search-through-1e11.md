# Searching the span-222 four-switch chart for real consecutive primes

This is a finite negative result for [Hadamard's minimum two-baseline chart](https://github.com/eliottcassidy2000/math/blob/81637f2d0f668b0962b44d2305824de877351b2a/research/hadamard-gilbreath-four-switch-two-baseline-span222.md), in contrast to the three-switch [actual prime cubes](https://github.com/eliottcassidy2000/math/blob/2117e46993aaa0318d2c15e7977aeae97cca2ee2/research/hadamard-gilbreath-two-full-consecutive-prime-cubes-mod30030.md). Check both orientations and all six **common** phases modulo 30,030 for each, through start height 100,000,000,000 inclusive.

**Result:** 145 starts passed the common designated prime sites. Only 10 start/word pairs passed all twelve designated primes. **None** had all intervening undesignated sites composite. Thus not even a single one of the 16 words is realized inside these common progressions through this height. Individual phases which work for only some masks, other span-222-like ramp templates, and larger starts are not excluded.

| First baseline | Common phase | Core-prime starts | All designated sites prime | Actual windows |
|---:|---:|---:|---:|---:|
| 12 | 3499 | 3 | 0 | 0 |
| 12 | 5809 | 16 | 1 | 0 |
| 12 | 8119 | 10 | 0 | 0 |
| 12 | 23519 | 12 | 0 | 0 |
| 12 | 25829 | 12 | 2 | 0 |
| 12 | 28139 | 11 | 1 | 0 |
| 24 | 1669 | 14 | 1 | 0 |
| 24 | 3979 | 13 | 1 | 0 |
| 24 | 6289 | 10 | 2 | 0 |
| 24 | 21689 | 20 | 0 | 0 |
| 24 | 23999 | 11 | 0 | 0 |
| 24 | 26309 | 13 | 2 | 0 |

For example, start 1,683,387,509 at phase 25,829 supports all twelve primes for masks 1 and 5, but the additional offset 102 is also prime for both. This is why the three stages of the count matter: admissible guard geometry, simultaneous primality at the designated sites, and consecutivity are distinct.

## Exact replay

All common phases avoid divisibility at the designated sites by 2,3,5,7,11,13. For each larger prime p ≤ sqrt(X+222), an obvious progression in the start index is marked composite for each core offset; p itself is exempt. All surviving optional sites and all undesignated even offsets are tested by trial division. The odd offsets are even numbers >2 and hence cannot be additional primes.

```js
const scan = (X)=>{
const M=30030,cut=Math.floor(Math.sqrt(X+222)),B=new Uint8Array(cut+1),P=[];for(let i=2;i<=cut;i++)if(!B[i]){P.push(i);for(let j=i*i;j<=cut;j+=i)B[j]=1;}
function inv(a,p){let b=p,x=1,y=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}return (x%p+p)%p;}
const constants=P.filter(p=>p>=17).map(p=>[p,inv(M%p,p)]), report=[];
function prime(n){if(n<2)return false;for(let p of P){if(p*p>n)break;if(n%p===0)return n===p;}return true;}
function mk(A,B,x,y,z,w){let s=[0];const b=j=>w>>j&1;for(let d of [A+6*b(0),A+6*(1-b(0)),A+6*b(1),A+6*(1-b(1)),x,y,z,B+6*b(2),B+6*(1-b(2)),B+6*b(3),B+6*(1-b(3))])s.push(s.at(-1)+d);return s;}
for(let [A,B,x,y,z,R] of [[12,24,12,18,24,[3499,5809,8119,23519,25829,28139]],[24,12,24,18,12,[1669,3979,6289,21689,23999,26309]]]){
let S=Array.from({length:16},(_,i)=>mk(A,B,x,y,z,i)),U=[...new Set(S.flat())],core=U.filter(j=>S.every(v=>v.includes(j)));for(let r of R){let n=Math.floor((X-r)/M)+1;let W=new Uint8Array(n);for(let j of core){for(let [p,ip] of constants){let s=((p-(r+j)%p)*ip)%p;for(let k=s;k<n;k+=p)if(k*M+r+j!==p)W[k]=1;}}
let count=Array(16).fill(0),raw=Array(16).fill(0),first=Array(16).fill(0);let coreCount=0;
for(let j=0;j<n;j++){if(W[j])continue;coreCount++;let start= r+M*j;for(let w=0;w<16;w++){if(S[w].some(t=>!core.includes(t)&&!prime(start+t)))continue;raw[w]++;if(Array.from({length:110},(_,i)=>2*(i+1)).some(t=>!S[w].includes(t)&&prime(start+t)))continue;count[w]++;if(!first[w])first[w]=start;}}
report.push({A,r,coreCount,raw,count,first});}}
return report;};
const R=scan(100000000000);
const totals=R.reduce((s,x)=>[s[0]+x.coreCount,s[1]+x.raw.reduce((a,b)=>a+b,0),s[2]+x.count.reduce((a,b)=>a+b,0)],[0,0,0]);
if (totals.join()!=="145,10,0") throw Error(totals);
```

## All individually eligible phases through ten billion

Each orientation has 80 phases admitting at least one word: 4 phases admit 1 mask, 14 admit 2, 32 admit 4, 24 admit 8, and 6 admit all 16. Keeping the same progression sieve, generate these phases by checking each word's twelve offsets modulo 2,3,5,7,11,13, and at a surviving core start test only the masks individually eligible in that progression. This broader scan through 10,000,000,000 found 402 core-prime starts, 9 all-designated-prime start/word pairs, and **zero consecutive-prime windows**. The only starts excluded from the small wheel test despite potentially being prime are 2,3,5,7,11,13; direct checking also excludes them. In particular a start of 2 makes all offsets even, and for each of 3,5,7,11,13 the next prime gap is smaller than the first gap of either chart. Thus the ten-billion result requires no shared-phase promise. Above that, only the earlier twelve common progressions were checked.
