# The eight near-minimal width-16 ramps have disjoint wheel classes

Use the [exact near-minimal even right-ramp band](https://github.com/eliottcassidy2000/math/blob/4f483434363849cf6a6730d35500c2e6fc91eaf1/research/gilbreath-even-right-ramp-exact-near-minimal-band.md). At width 16 its eight shifts are c=1,2,4,7,8,11,13,14. The 17 physical offsets of shift c are 2ck+k(k−1) for k=0,…,16, with additions 2,30,228 at k=14,15,16.

**Exact wheel routing:** those eight templates occupy **disjoint** start residue sets modulo 2310. Their class counts are 6,4,8,12,4,20,8,12, totaling 74. In particular a start greater than 11 can be eligible for at most one template even before testing any larger prime. The wheel modulo 210 does not route uniquely: exactly two unordered shift pairs remain possible together, {4,13} and {8,14}. Both are ruled out by 11. This is a relation among distinct templates at the same start; it is not a comparison of their individual densities.

**Endpoint-prime sieve:** among starts at most 10^9, exactly one makes all 17 endpoints prime: **c=4 at start 5783**. It has peak 236 and span 596. It is not a consecutive-prime packet; there are **57** extra primes inside the span, the first being 5807.

| Shift | Classes mod 2310 | Longest prime initial endpoint run | First start attaining that run |
|---:|---:|---:|---:|
| 1 | 6 | 11 | 180078317 |
| 2 | 4 | 10 | 169973719 |
| 4 | 8 | 17 | 5783 |
| 7 | 12 | 10 | 59 |
| 8 | 4 | 10 | 671044513 |
| 11 | 20 | 14 | 37 |
| 13 | 8 | 12 | 83 |
| 14 | 12 | 14 | 223 |

The runs in this table are among starts surviving the wheel for **all 17 offsets** (plus direct tests at starts <=11), not maxima among starts rejected by that wheel. For the hit the marked endpoints are
```
5783, 5791, 5801, 5813, 5827, 5843, 5861, 5881, 5903,
5927, 5953, 5981, 6011, 6043, 6079, 6143, 6379.
```

## Exact replay

For each small wheel prime, exclude the negative of each offset class. CRT multiplies the sizes for each named template, but a pair must use the intersection at each prime. Testing the 28 unordered pairs gives first failures at 3 (16 pairs), 5 (10), and 11 (2). This is the distinction between a merged wheel count and a *named* wheel routing map, much as [the reciprocal Latin fringe](https://github.com/eliottcassidy2000/math/blob/8d4d7004c1bd7da9160b16946d64e0693f014286/05-knowledge/results/105_latin_reciprocal_fringe_20261130/README.md) retains the quotient coordinates before inverting the rows. Here the property is disjointness of inverse images, not a shared arithmetic law for Latin squares.

The sieve stores only odd numbers and tests all primes up to the square root of each padded segment endpoint. Progressions enumerate every wheel-admissible start once; direct trial division handles the exceptions where endpoints may equal a wheel prime. The last segment still checks all padded endpoint values of a start at the cutoff. No probable-prime test is used.

```js
function audit(X){
const C=[1,2,4,7,8,11,13,14],W=2310,M=2000000;
function offsets(c){return Array.from({length:17},(_,k)=>2*c*k+k*(k-1)+(k===14?2:k===15?30:k===16?228:0));}
const O=C.map(offsets),R=O.map(a=>Array.from({length:W},(_,r)=>r).filter(r=>a.every(x=>[2,3,5,7,11].every(p=>(r+x)%p))));
const seen=new Set();for(const a of R)for(const x of a){if(seen.has(x))throw Error("routing");seen.add(x);}
const lim=Math.floor(Math.sqrt(X+1000)), pp=[];for(let n=3;n<=lim;n+=2)if(pp.every(p=>p*p>n||n%p))pp.push(n);
const best=C.map(()=>[0,0]), full=C.map(()=>[]);
const cnt=C.map(()=>Array(18).fill(0));
for(let L=13;L<=X;L+=2*M){
 const U=Math.min(L+2*M-1,X), end=U+1000;
 const Z=new Uint8Array(((end-L)>>1)+1);
 for(const p of pp){if(p*p>end)break;let j=Math.max(p*p,p*Math.ceil(L/p));if(!(j&1))j+=p;for(j=(j-L)>>1;j<Z.length;j+=p)Z[j]=1;}
 for(let z=0;z<C.length;z++){const a=O[z].map(x=>x>>1);for(const r of R[z])for(let s=L+(r-L%W+W)%W;s<=U;s+=W){
  let j=0,i=(s-L)>>1;while(j<a.length&&!Z[i+a[j]])j++;
  cnt[z][j]++;
  if(j>best[z][0]||j===best[z][0]&&s<best[z][1])best[z]=[j,s];
  if(j===a.length)full[z].push(s);
 }}
}
for (let s=2;s<13;s++){
 for(let z=0;z<C.length;z++){let j=0;while(j<O[z].length){const n=s+O[z][j];let ok=n>=2;for(let p=2;p*p<=n;p++)if(n%p===0){ok=false;break;}if(!ok)break;j++;}
 if(j>best[z][0]||j===best[z][0]&&s<best[z][1])best[z]=[j,s];if(j===O[z].length)full[z].push(s);}
}
return {C,R:R.map(x=>x.length),best,full,cnt};
}
const z=audit(1000000000);
if(JSON.stringify(z.R)!==JSON.stringify([6,4,8,12,4,20,8,12]))throw Error("class counts");
if(JSON.stringify(z.full)!==JSON.stringify([[],[],[5783],[],[],[],[],[]]))throw Error("hits");
const q=[];const isPrime=n=>{for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>=2;};
for(let n=5783;n<=6379;n++)if(isPrime(n))q.push(n);
if(q.length!==74)throw Error("interior primes");
console.log(z);
```

No start in the eight-template band through this cutoff realizes a consecutive packet. The argument does not rule out occurrences above the cutoff or outside the band, and makes no claim about the prime-anchored Gilbreath conjecture.
