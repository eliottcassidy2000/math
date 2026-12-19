# Complete prime-probe blindness survives an actual append

**Finite exact, consecutive-prime windows.** The [earlier four-pulse example](https://github.com/eliottcassidy2000/math/blob/2041a52b2f1eebfca7d4f7526a2370aea540e244/research/gilbreath-prime-valued-blindness-breaks-after-common-real-pulses.md) loses complete blindness after one append. A three-height pair below keeps **all** prime-valued first-cooling responses identical at **two successive bases**. The common real feed later separates them on the fourth append.

The unedited local windows are:
```
7354001 7354019 7354021 7354027 7354033 7354063 7354069 7354079
3225821 3225823 3225841 3225847 3225853 3225883 3225889 3225899
```
Start at the fourth prime on each line. Their three-height fronts (3,2,6) and (3,6,2) share the full mod-4 row, hot mask, height histogram and first height. A response is the first zero-based **old** index j of a hot cell whose own fold outputs at most 1; old index 0 is included.

| Real half-gap | First old index A | First old index B |
|---:|---:|---:|
| 3 | 0 | 0 |
| 15 | none | none |
| 3 | 1 | 1 |
| 5 | 4 | 5 |

At the initial bases the exact separating hypothetical half-gaps are (1,5,6,7,8,9,10); the divisor pairs in the code show that **each** proposes composites at both bases. After the first append the states are (3,0,2,4) and (3,0,6,4). The new separation set is (1,5,6,8,9,10,12,13,14); every proposal is again composite at both updated bases. No probe larger than the maximum total old height plus one can cool at any site, because all prefix subtractions stay above one.

After the second append, h=8 separates and proposes a prime at both bases: 7354079 and 3225899. The actual next half-gap is only 3, which does not separate. Thus (i) complete blindness can persist for more than one state, and (ii) leaving that equivalence class need not show up on the very next actual input. This is a concrete distinction between [a hidden mark and an advancing state](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md).

## Replay

```js
const w=[[7354001,7354019,7354021,7354027,7354033,7354063,7354069,7354079],[3225821,3225823,3225841,3225847,3225853,3225883,3225889,3225899]];
const guards=[[[1,3,3],[5,31,103],[6,7,7],[7,3,3],[8,23,61],[9,5,5],[10,3,3]],[[1,3,3],[5,23,61],[6,5,5],[8,83,17],[9,281,11],[10,3,3],[12,173,19],[13,3,3],[14,11,419]]];
function prime(z){if(z<2)return false;for(let d=2;d*d<=z;d++)if(z%d===0)return false;return true;}
function add(a,h){return [h,...a.map(v=>h=Math.abs(h-v))];}
function first(a,h){const b=add(a,h);return a.findIndex((v,i)=>v>=2&&b[i+1]<=1);}
for(const v of w){
 const p=[];for(let k=v[0];k<=v.at(-1);k++)if(prime(k))p.push(k);
 if(String(p)!==String(v))throw Error("omission");
}
const go=v=>v.slice(1,4).reduce((a,p,i)=>add(a,(p-v[i])/2),[]);
let a=go(w[0]),b=go(w[1]),hist=[];
if(String(a)!=="3,2,6"||String(b)!=="3,6,2")throw Error("start");
for(let i=0;i<4;i++){
 const p=w[0][i+3],q=w[1][i+3],h=(w[0][i+4]-p)/2;
 if(h!==(w[1][i+4]-q)/2)throw Error("feed");
 if(i<2){
  const lim=1+Math.max(a.reduce((x,y)=>x+y),b.reduce((x,y)=>x+y)),hits=[];
  for(let k=1;k<=lim;k++)if(first(a,k)!==first(b,k))hits.push(k);
  if(String(hits)!==String(guards[i].map(g=>g[0])))throw Error("separating set");
  for(const [k,d,e] of guards[i])
   if(!(d>1&&d<p+2*k&&(p+2*k)%d===0&&e>1&&e<q+2*k&&(q+2*k)%e===0))throw Error("divisors");
 }
 if(i===2&&!(prime(p+16)&&prime(q+16)&&first(a,8)!==first(b,8)))throw Error("available separator");
 hist.push([h,first(a,h),first(b,h)].join());a=add(a,h);b=add(b,h);
}
if(hist.join(";")!=="3,0,0;15,-1,-1;3,1,1;5,4,5")throw Error(hist);
```

This certificate concerns unanchored real windows, not infinite recurrence or the wall from 2.
