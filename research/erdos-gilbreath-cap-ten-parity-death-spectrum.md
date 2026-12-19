# Cap ten: every hot window of 41–46 gaps has one named 27-gap carry

The [46-gap frontier census](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md) counted the extremizers. Here a different enumeration starts at a **named hot pentagon cone**, then extends both sides by forced parity. It recovers the frontier and gives the complete parity-death spectrum and every near-frontier count.

**Consequences for actual primes, with ordinary gaps at most ten and starting prime above 47.** No hot apex survives depth 46 (47 or more gaps). If the window has 41–46 gaps and apex 2, the first all-even row must be **row 27** (input is row 0). Among the Pascal-selected 27-gap cones, exactly **one** then has apex 3. These are necessary conditions; the residue extremizers are not known consecutive-prime examples.

## Why a hot core is necessary

Use the [even-carry formula](https://github.com/eliottcassidy2000/abstract-structures/blob/3503286cd11d72479f6b7819bc974a4e87fa78df/abstract-concepts/gilbreath-cap-ten-even-apex-finite-carry.md) and the [31-gap pentagon census](https://github.com/eliottcassidy2000/math/blob/0208ad50dc1a2bf8d4bfaae670a0a10132903cc5/research/hadamard-gilbreath-cap-ten-complete-wheel-pentagon-census.md). A hot odd apex stops by 31 gaps. An even apex after first parity death at row s≥3 requires a nonempty XOR of height-3 entries from the preceding all-odd row. Take one participating height-3 entry. It lies on a pentagon word of s gaps, and its left offset u is a binary submask of n−s. If s>31 the core cannot exist. Below s=3 the [independent early-death census](https://github.com/eliottcassidy2000/abstract-structures/blob/ff29a3ee571ec288259618372a645a6cd330fa66/concepts/local-update-global-read/gilbreath-cap-ten-early-parity-death-33-gap-cutoff.md) already bounds widths by 28 in the hot case.

For each s=3,…,31 enumerate all eligible marked pentagon cores. Since each s-term parity apex around the core must be 1, the next bit required on either side is **forced** by the most recent s−1 bits and the row-(s−1) Pascal mask. Keep all allowed half-gaps 1,…,5 of that parity. Every extension removes its new endpoint's forbidden translation class at each wheel prime. Two opposite extensions glue exactly when their possible translation masks intersect at every prime. No mixed-side s-gap subwindow remains unchecked; to straddle both sides of the original s-gap core would take at least s+2 gaps. Enforce the named submask and check the integer apex (to account for cancellation of several marks).

The procedure terminates: the through-11 wheel has a gap larger than ten, recurring each period, so no extension can cross that barrier. Testing the additional primes through 47 at the end only removes candidates. The resulting max of 46 leaves at most 47 marked prime positions, so no larger prime can block any retained tuple. This is therefore an exact full-wheel spectrum in the stated range, not merely a first-moduli upper bound.

## Results

```
first all-even row s:
3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31
largest hot width (in gaps):
7 33 21 27 28 29 17 28 22 31 30 28 30 31 31 38 29 31 32 33 37 33 39 33 46 38 34 32 40
```

For lengths 41,…,46 the respective numbers of distinct oriented all-wheel words are **24, 36, 16, 8, 4, 4**. Every such word has just one Pascal-selected height-3 cone. The following is one 46-gap extremizer, written in half-gaps:
```
5123432151545151545154545433243533432123151215
```
Its selected cone starts at the first half-gap; in the reversed word the corresponding selected cone starts at offset 19. Completeness and the singleton count follow by enumerating *marked* core positions and deduplicating the surrounding word without its mark. This is a stricter read than only keeping the terminal value 2: above length 40 the cancellation mechanism disappears on the surviving wheel tuples.

## Replay

The JavaScript below runs as a single function. In spectrum mode it counts marks at lengths 41–46; otherwise it returns the maximum by first all-even row. The direct apex calculation is independent of the core-selection test.

```js
function census(spectrum = false) {

const gcd=(a,b)=>b?gcd(b,a%b):a, P=2310, allowed=Array.from({length:P},(_,x)=>gcd(x,P)===1), words=new Set();
const ps=[3,5,7,11,13,17,19,23,29,31], full=ps.map(p=>2**p-1);
function gen(x,w){if(w.length>=(spectrum?27:3)){let t=w.length-2,v=0;for(let j=0;j<=t;j++)if((j&t)===j&&Math.abs(w[j]-w[j+1])===4)v^=1;if(v)words.add(w.join(""));}if(w.length===31)return;const h=w.at(-1);for(const z of [1+(h+3)%5,1+h%5]){const y=(x+2*z)%P;if(allowed[y])gen(y,[...w,z]);}}
for(let x=1;x<P;x+=2)if(allowed[x])for(let h=1;h<=5;h++)if(allowed[(x+2*h)%P])gen((x+2*h)%P,[h]);
function cut(m,v){let a=m.map((x,i)=>x&~(1<<(((-v%ps[i])+ps[i])%ps[i])));return a.every(x=>x!==0)?a:null;}
let table={},marked={};
for(const key of words){if(spectrum&&key.length!==27)continue;const w=[...key].map(Number),s=w.length,t=s-1;let m=full.slice(),off=0;for(const h of [0,...w]){off+=2*h;m=cut(m,off);if(!m)break;}if(!m)continue;
let row=table[s]??={cores:0,max:0,count:0,at:null};row.cores++; 
function extend(w,off,m,dir,list){
 list.push([w,off,m]);if(w.length>120)throw new Error("too far");
 let b=1;
 if(dir===1){for(let j=0;j<t;j++)if((j&t)===j)b^=w[w.length-t+j]&1;}
 else {for(let j=1;j<=t;j++)if((j&t)===j)b^=w[j-1]&1;}
 for(let h=b?1:2;h<=5;h+=2){const o=off+dir*2*h, a=cut(m,o);if(a)extend(dir===1?[...w,h]:[h,...w],o,a,dir,list);}}
let L=[],R=[];extend(w,0,m,-1,L);extend(w,off,m,1,R);row.count+=L.length+R.length;
for(const [a,oo,am] of L)for(const [b,pp,bm] of R){const len=a.length+b.length-s;if(spectrum ? len<41 : len<=row.max)continue;if(!am.every((x,i)=>(x&bm[i])!==0))continue;
const u=a.length-s,n=len-s;
if((u&n)!==u)continue;
let w0=a.slice(0,u).concat(b),v=w0.slice();for(let k=v.length-1;k>0;k--)for(let j=0;j<k;j++)v[j]=Math.abs(v[j+1]-v[j]);if(v[0]!==2)continue;let q=[0];for(const x of w0)q.push(q.at(-1)+2*x);if([37,41,43,47].some(p=>new Set(q.map(x=>x%p)).size===p))continue;row.max=Math.max(row.max,len);row.at=[w0.join(''),u];
if(spectrum){const b=marked[len]??=new Map(), key=w0.join(''); const a=b.get(key)??new Set();a.add(u);b.set(key,a);}}
}
return spectrum ? Object.fromEntries(Object.entries(marked).map(([n,b])=>[n,[b.size,Math.max(...[...b.values()].map(a=>a.size))]])) : table;
}
```
