# Mixed cap-five edge deficits: a 60-gap return on 7# collapses to 27 on 11#

The [three-deficit Pascal return](https://github.com/eliottcassidy2000/math/blob/b5a047f88516fbab96332fb2de2bb4c7ace95687/research/littlewood-gilbreath-third-deficit-rule90-return-horizons.md) stays literally Boolean after normalization. At budgets four and five one must also allow edges of height 1 or 2; counting just Pascal pulses would miss them. Use the [boundary-state lesson from cap-three contact](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md): keep the entire exposed column needed for the next update.

The last lengths of half-gap words of cap five with cumulative drive at least 3r+3−d are:

| Wheel | d=3 | d=4 | d=5 | d=6 | d=18 |
|---|---:|---:|---:|---:|---:|
| 7# | 33 | 34 | 35 | 60 | not tested |
| 11# | 25 | 26 | 26 | **27** | 38 |
| 13# | 21 | 22 | 22 | **22** | 28 |
| 17# | 21 | 22 | 22 | **22** | 28 |

At deficit at most six the last length with **two separate recoveries** (two successive pairs 0→3 in the edge trace after fold two) is only **32** on 7# and **21** on 11#, 13#, 17#. Hence the giant 7# extension is not two successive excursions. There are exactly four different 60-gap words, with one recovery each and zeros at folds 30 and 31. Those words never reach the 11# frontier. The [independent infinite-return wheel result](https://github.com/eliottcassidy2000/abstract-structures/blob/544651da5f1b876280c41a357c575905136fe0a9/research/gilbreath-cap-five-sharp-ten-unit-infinite-return.md) concerns the weaker wheel; even allowing eighteen units on 11# does not approach its 60-gap witness.

## Exhaustive state update

For a prefix of n gaps keep the rightmost entries C_0,…,C_(n−1) of the triangular array, one per fold. When adding a gap g, set D_0=g and D_i=|D_(i−1)−C_(i−1)|. This is exactly the new rightmost column; only D_n is a new edge entry. Charge the difference from 5, 4, or 3 as appropriate. No admissible prefix can refund deficit, by the [mod-3 cap](https://github.com/eliottcassidy2000/math/blob/66c67078705099433aae78342a5fea710a00bd63/research/gilbreath-mod3-edge-drive-and-wheel-saturation-horizons.md), so an empty layer excludes every longer word. For each prime independently, retain a mask of allowed origin residues. Delete from it the new forbidden origin (the negative of the cumulative offset). All masks being nonempty is equivalent by CRT to one actual wheel origin; the method is not requiring independent origins for different prefixes.

```js
function run(ps,D=6){
 const all=ps.map(p=>(1<<p)-2);
 let layer=[{x:0,C:[],m:all,d:0,z:0,hi:false,zs:0,ret:0,b:-1,w:''}], n=0;
 let H=Array(D+1).fill(0),J=H.slice(),K=H.slice(),counts=[],peaks=H.slice(),best=H.slice(),trueTwo=H.slice(),last=[],examined=0;
 while(layer.length){
  n++;
  let next=[];
  for(const a of layer)for(let g=1;g<=5;g++){
   examined++;
   let x=a.x+g,m=ps.map((p,i)=>a.m[i]&~(1<<((p-x%p)%p)));
   if(m.some(q=>!q)) continue;
   let C=[g];for(let v of a.C)C.push(Math.abs(C.at(-1)-v));
   let b=C.at(-1),d=a.d+(n===1?5:n===2?4:3)-b;
   if(d>D)continue;
   const low=n>=3, z=a.z+(low&&b===0?1:0),hi=a.hi||(low&&b===3&&a.z>0),zs=low&&b===3?z:a.zs,w=a.w+g,ret=a.ret+(n>=4&&b===3&&a.b===0?1:0);
   for(let e=d;e<=D;e++){H[e]=n;if(hi)J[e]=n;if(zs>=2)K[e]=n;if(ret>=2)trueTwo[e]=n;}
   next.push({x,C,m,d,z,hi,zs,ret,b,w});
  }
  const count=Array(D+1).fill(0);for(const a of next)count[a.d]++;
  for(let e=0;e<=D;e++){peaks[e]=Math.max(peaks[e],count[e]);if(count[e])best[e]=next.find(a=>a.d===e).w;}
  counts.push(count);if(next.length)last=next.map(a=>[a.w,a.ret]);layer=next;
  if(n>120)throw Error("unbounded");
 }
 return {n,H,J,K,peaks,best,counts:counts.slice(-4),trueTwo,last,examined};
}
const all=[3,5,7,11,13,17];
const rows=[3,4,5,6].map(k=>run(all.slice(0,k)));
const ext=[4,5,6].map(k=>run(all.slice(0,k),18).H[18]);
if(String(rows.map(r=>r.H.slice(4)))!=="34,35,60,26,26,27,22,22,22,22,22,22" ||
   String(rows.map(r=>r.trueTwo[6]))!=="32,21,21,21" ||
   String(ext)!=="38,28,28" ||
   rows[0].last.length!==4 || rows[0].last.some(([w,r])=>w.length!==60||r!==1))
 throw Error("frontier");
for(const [w] of rows[0].last){
 let a=Array.from(w,Number), t=0,zeros=[];
 while(a.length){if(!a[0])zeros.push(t);t++;a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
 if(String(zeros)!=="30,31")throw Error("zero pair");
}
```

This is a finite wheel certificate and a necessary test for prime blocks under a local gap cap, not a bound on the leading-one wall. The extra guards can be stricter than a correction to the equality graph: the 60-gap example itself spends exactly six units and really is two Pascal columns, while mixed words are needed for the general budget calculation.
