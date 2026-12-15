# One raw gap drives both sides of the 248-gap cold reset

Fix the actual consecutive-prime gap tape around the 248-gap endpoint 191,913,031; replace **only that raw gap** by a positive multiple of four G and freeze all other raw gaps. This is a correlated perturbation of the [depth-172 248-gap fixture](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md), not a new prime sequence. The offset k denotes the original gap endpoint's prime rank. The physical prime labels on the right are not claimed to remain prime. Heights below are raw, not divided by two.

**Exact threshold:** the original 143 positive-depth stepped guard cells and its in-strip depth-172 baseline tests all obey cap four exactly for **G≤248** in this ray. All positive multiples of four up to 248 were checked by an independent segmented sieve and integer folds. G=252 and 256 fail by replay. For G≥260 the single endpoint cell at (k,235) already fails: keeping the incoming G as the right-boundary gap, its 234 sibling tolls are independent of G and sum to exactly 252. Since G≥252, subtraction never changes sign on this boundary, so the height is G−252. This establishes the upper tail without any artificial cutoff.

## What the cold reset does and does not forget

The entering seven heights at k+62 through k+68 are exactly (2,2,0,0,0,2,2) throughout G=4,8,…,272. The full 26-entry right edge based at k+43 and ending k+68 is the actual one for **every G≤248** in the ray. At 252 it differs only in its deepest entry, from 2 to 6; all seven entering heights are still unchanged. It is outside the supplied initial register in the [twelve-state synchronization theorem](https://github.com/eliottcassidy2000/math/blob/cd504cf0916937946d54c60a4113a17377f2a162/research/gilbreath-248-edge-synchronization.md). Thus a cold word by itself cannot reset a new hot state just because the word resets the original finite register.

Even exact equality of a local edge does not imply later input heights are common when the old source is a **raw gap** shared by the downstream packet. G=244 and 248 give identical full edges at +68, but the later depth-172 triple at +96…+98 is (2,2,0) versus (6,6,4). Both descents at +98 (depths 173 and 174) are 2 in both cases; G=252 gives (10,10,8) and both descents remain 2. Independently changing height +98 from 4 to 0 would instead break the guard, as shown in the separate height-switch model. The raw edit moves the companion heights together, so its local behavior cannot be substituted for that independent toggle. Conversely the two safe descent cells at G=252 do not certify the whole guard. At G=252 there are 15 positive-depth failures and two baseline failures.

The guard at G=248 uses actual primes. Bounding G with all other gaps frozen derives a finite guard without assuming each non-0/4 height exact, but does not give a guard when the other prime gaps vary. A full edge can be safely retired only for known common future inputs, or when the old raw source has actually exited their cones.

## Replay

```js
const P0=191913031,L=P0-11000,R=P0+9000,mark=new Uint8Array(R-L+1);
for(let p=2;p*p<=R;p++)for(let j=Math.ceil(L/p)*p;j<=R;j+=p)mark[j-L]=1;
const P=Array.from(mark).flatMap((x,i)=>x?[]:[L+i]),k=P.indexOf(P0),MIN=-80,MAX=180,lo=k+MIN-172;
if(P[k-1]!==191912783||lo<0||k+MAX>=P.length)throw Error("anchor");
const gaps=P.slice(lo+1,k+MAX+1).map((v,i)=>v-P[lo+i]),slot=k-lo-1;
const step=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
function base(G){let x=gaps.slice();x[slot]=G;for(let j=1;j<172;j++)x=step(x);return x;}
function edge(x){let e=[];for(const v of x){const f=[v];for(const u of e)f.push(Math.abs(f.at(-1)-u));e=f;}return e;}
const g=j=>0<=j&&j<=65?63:96<=j&&j<=97?3:104<=j&&j<=108?4:0;
function guard(x){
 let bad=[],n=0;
 for(let d=0;d<=63;d++,x=step(x))
  for(let j=MIN+1;j<=MAX;j++)
   if(g(j)<=d&&d<=Math.max(g(j),g(j-1))){
    if(d)n++;
    if(x[j-MIN-d]>4)bad.push([j,d,x[j-MIN-d]]);
   }
 if(n!==143)throw Error(n);
 return bad;
}
const band=(x,i,j)=>x.slice(i-MIN,j+1-MIN),sig=x=>edge(band(x,43,68));
const clean=sig(base(248));
for(let G=4;G<=248;G+=4)if(guard(base(G)).length||sig(base(G)).join()!==clean.join())throw Error(G);
for(let G=4;G<=272;G+=4)if(band(base(G),62,68).join()!=="2,2,0,0,0,2,2")throw Error(G);
for(const [G,ap,cells,triple] of [[244,2,0,"2,2,0"],[248,2,0,"6,6,4"],[252,6,17,"10,10,8"],[256,10,21,"14,14,12"]]){
 const x=base(G),e=sig(x);
 if(e.slice(0,25).join()!==clean.slice(0,25).join()||e[25]!==ap||
    guard(x).length!==cells||band(x,96,98).join()!==triple)throw Error(G);
 const b=step(x),c=step(b);
 if(b[98-MIN-1]!==2||c[98-MIN-2]!==2)throw Error("false satellite conclusion");
}
let toll=0,T=gaps.slice(slot-234,slot);
while(T.length){toll+=T.at(-1);T=step(T);}
if(toll!==252)throw Error(toll);
```
