# The cap-12 common wheel permits only two jointly responsive mod-5 boxes

Here responsive means the mod-5 vacancy count depends on that bit for at least one setting of the others, not that a single read always recovers it. Assume independent one-cut midpoint boxes and fixed fillers, a raw gap cap of 12, and common-union admissibility. If every box is responsive at 5, there are **at most two boxes**. The [span-82 two-box example](https://github.com/eliottcassidy2000/math/commits/main/?path=research/gauss_gilbreath_cap12_prime5_two_switch_span82_20261213.md) attains this and has a genuine pair interaction. Three geometrically eligible boxes can fit, but then at least one bit is invisible to the mod-5 factor. This is only about the single prime 5, not the total singular series.

All active boxes have shape b+{0,10,18 or 22,30,40}; after translation, mod 3 forbids residue 2, mod 7 forbids residue 6, and every box base is a multiple of 42. A missing class at 5 permits at most two base classes. If both occur, the two classes that can vary cannot be filled by any fixed bridge label, or the corresponding phase no longer contributes any bit. The [mixed-phase bridge calculation](https://github.com/eliottcassidy2000/math/commits/main/?path=research/gauss_gilbreath_cap12_three_midpoint_boxes_and_prime5_bridge_obstruction_20261213.md) then gives component spans ≤92 but forces some bridge of span ≥128 once three boxes are present. So the only additional case is a single base phase.

## One phase cannot support three responsive boxes either

All bases are now multiples of 210. The two switch residues are 2 and 3 modulo 5. To keep any variation at least one must stay free of fixed labels. Since the union also needs a missing residue, at most one of 1 and 4 can occur. The fixed fillers therefore lie in one of four possible masks:
`{0,2,1}, {0,2,4}, {0,3,1}, {0,3,4}`.
For the first and last masks the base 210-wheel itself has component span at most 100 under raw gap cap 12, but any bridge between different same-phase boxes has span ≥170. Discard these masks.

Include the mandatory common hole at 13 in the other two masks. It has the same effect on maximum component length for every choice of the hole: translate by a multiple of 210 to take it to 0 mod 13. The permitted wheel on 2730 is explicit; both remaining masks have maximum component span exactly 504. Thus any bridge has span at most 504, so a successive base displacement, which is a multiple of 210, can be only 210 or 420.

For any three consecutive boxes there are now just four pairs of displacement values. Their bare-box union leaves the following options mod 13:
* (210,210): no hole.
* (210,420): only hole 8.
* (420,210): only hole 12.
* (420,420): holes 2,3,6,7,11.

For every listed hole and each of the two remaining masks, at least one of the two bridges contains a forced gap greater than 12 in the complete permitted residue list. A subset of that list cannot cross it. This finishes the upper bound with one finite certificate at prime 13, not a heuristic density argument.

## Replay

```js
const ck=(x,s)=>{if(!x)throw Error(s);};
const S=[[0,2,1],[0,2,4],[0,3,1],[0,3,4]];
const base=(x,s)=>x%2===0&&x%3!==2&&x%7!==6&&s.includes(x%5);
const box=b=>[0,10,18,22,30,40].map(x=>x+b);
function component(M,good){
 const a=Array.from({length:M},(_,i)=>i).filter(good),cut=[];
 for(let j=0;j<a.length;j++){
  const u=a[j],v=j+1<a.length?a[j+1]:a[0]+M;
  if(v-u>12)cut.push([u,v]);
 }
 if(!cut.length)return Infinity;
 return Math.max(...cut.map(([u,v],j)=>u+(j?0:M)-cut[(j+cut.length-1)%cut.length][1]));
}
for(let i of [0,3])ck(component(210,x=>base(x,S[i]))===100,"first wheel");
for(let i of [1,2])ck(component(2730,x=>base(x,S[i])&&x%13!==0)===504,"second wheel");
for(let a of [210,420])for(let b of [210,420]){
 const B=[0,a,a+b], U=B.flatMap(box);
 for(let h=0;h<13;h++)if(!U.some(z=>z%13===h))for(let i of [1,2]){
  let pass=true;
  for(let j=0;j<2;j++){
   const x=B[j]+40,y=B[j+1],w=[];
   for(let z=x;z<=y;z+=2)if(base(z,S[i])&&z%13!==h)w.push(z);
   if(w[0]!==x||w.at(-1)!==y||w.some((v,k)=>k&&v-w[k-1]>12))pass=false;
  }
  ck(!pass,"surviving triple "+[a,b,h,i]);
 }
}
```
