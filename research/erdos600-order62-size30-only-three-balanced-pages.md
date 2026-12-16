# Size 30 leaves only three balanced isolated Schläfli pages

By the [exterior exclusion](https://github.com/eliottcassidy2000/math/blob/12417818fd01ea503135ca846c67e99933af2057/research/erdos600-order62-size30-all-exterior-cases-excluded.md), a largest-size-30 lift beating 648 must be isolated on a triangle. Its smaller fibers sum to 32. All splits with the smaller of these fibers **at most 13** are now excluded. The only remaining size-30 pages are **(14,18,30), (15,17,30), (16,16,30)**. This is a fixed-host upper screen.

For the skewest splits the old local and single-axis cuts suffice. The reference-marked lean LP excludes the remaining records at (11,21,30) and (12,20,30). On **(13,19,30)** it leaves 51. Use the [shape-refined common-histogram certificate](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) on these. Every one of those records has bound **at most 642** (not a bound on records already excluded at 648 by earlier cuts).

## Extend the large-matching cap to every side length

For any induced (r,r,r) matching link there are r²−r holes on its rectangle. Two such links on a board with H holes share at least g=2(r²−r)−H holes. If the overlap uses a' rows and b' columns and z common actual edges, the first matching gives a'+b'≤r+z. Thus the common holes number at most floor((r+z)²/4)−z. Let z₀ be the least nonnegative z compatible with g≤floor((r+z)²/4)−z. If z₀>0 all such links repeat at least z₀ edges per pair. Each repeated edge pays for only one pair, so their count k satisfies z₀ binom(k,2)≤rk/2, or k≤1+floor(r/z₀). Subtract one available slot if the marked reference itself is that matching type. This generalized matching cap is valid for the different rectangle dimensions of the size-30 pages.

## Replay

Use the parent verifier through `dual`, single-axis `F`, and the marked-reference `LPlean` from the [reference coverage card](https://github.com/eliottcassidy2000/abstract-structures/blob/d39409bfa81a1b13a7322f7bbd9e924328d2212b/abstract-concepts/erdos600-marked-reference-low-hole-coverage.md). For the remaining (13,19,30) records use the shape-refined `LP` and shape helper in the size-31 closure, but replace its (8,8,8) cap by:
```js
for(let r=2;r<=Math.min(a,b);r++){
 const g=2*r*(r-1)-H;
 if(g<=Math.floor(r*r/4))continue;
 let z=1;
 for(;z<=r;z++) if(Math.floor((r+z)**2/4)-z>=g)break;
 const cap=1+Math.floor(r/z)-(U===r&&V===r&&E===r?1:0);
 D.push([cap,T.map(([u,v,e])=>Number(u===r&&v===r&&e===r)),["purematching",r,z]]);
}
```
The cap also works before the shape refinement. This is the skew-page driver:
```js
const stats=[];
for(let a=1;a<=13;a++){
 const b=32-a;if(local(a,b,30)<=648)continue;
 records.length=0;anchored(a,b,30,648);
 const K=records.filter(w=>{
  const [a,b,c,x,U,V,E,J]=w;return F.every(fn=>fn(w)>648&&fn([b,a,c,x,V,U,E,J])>648);
 });
 let Q=K.filter(w=>LPlean(w)[0]>648);
 stats.push([a,b,records.length,K.length,Q.length]);
 if(a===13){
  const R=[];
  for(let w of Q){
   let v=LP(w)[0];if(v<=648){R.push(v);continue;}
   const S=refShapes(...w.slice(4,7)),base=dual(w,648,true),M=new Map();
   for(let shape of S)for(let t of refinedTypes(w,base,shape)){
    const k=t.slice(0,3).join(",");
    if(!M.has(k)||M.get(k)[3]>t[3])M.set(k,t);
   }
   R.push(LP(w,[...M.values()])[0]);
  }
  if(R.length!==51||Math.max(...R)!==642)throw Error(R);
 }
}
if(JSON.stringify(stats)!=="[[9,23,0,0,0],[10,22,0,0,0],[11,21,556,1,0],[12,20,3507,1901,0],[13,19,6201,4877,51]]")throw Error(stats);
```
The 51 refined bounds are:
```
623,623,632,625,624,626,626,628,627,627,629,628,630,630,629,628,630,627,632,631,630,632,633,633,632,631,630,634,634,636,631,638,640,636,632,634,638,638,633,640,639,638,637,641,640,639,642,637,635,637,640
```
