# The marked K4 for a cap-three driver, and the fold obstruction beyond it

Begin with the [marked four-tournament contact chart](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e) and [one odd-entry check per wall block](https://github.com/eliottcassidy2000/abstract-structures/commit/342a4d7e50b37e79c28bbefee645f90ef9673390). A new question is how much of an uncertain initial height a *known exact driver* can forget. Mark the four vertices by heights (0,1,2,3), or equivalently by (parity, higher bit). The driver's updates are directed maps of these marked vertices, not automorphisms of any one tournament.

## Exact reset and the two invariant parity fibres

For driver height y in {0,1,2,3}, write F_y(x)=|x−y|. Each update sends the two parity fibres into distinct parity fibres. On the two choices {p,p+2} in a given fibre the map is injective except for y=p+1, when both give exactly 1. Therefore a prescribed driver word forgets the initial upper bit for a marked starting parity **iff** some driver equals the then-current midpoint p(t)+1. The two starting parities are tracked by XOR of the driver parities, so the criterion is known without the unknown upper bit. After the first reset the exact integer trajectory is recovered by starting at height 1 on the next tick.

In a width-r strip with exact right trace and known parity masks, work leftwards. Once the trace of column i+1 is fixed after time s, any midpoint hit of column i at or after s gives an exact restart from 1, independent of its old higher bit. This suffices to forget all initial upper bits if the successive hits exist. It does not say the restarted wall stays binary. Nor can the midpoint hypothesis be replaced by infinitely many appearances of 1, or even all four driver values. Choose a binary driver-parity tape with arbitrarily long runs of both colors and arrange even and odd cumulative phase during infinitely many 0-runs. For starting parity p(0)=0 choose y=p?0:2 on a zero driver bit, and y=p?1:3 on a one driver bit, using the tracked p before each tick. All four y values can occur infinitely often, but y never equals p+1. The two starts 0 and 2 do not coalesce. This is a synthetic exact-driver example, not prime data.

## Why size four looks accidentally complete

For any cap H, every driver word gives a walk F(0),...,F(H) with absolute adjacent increment one. At H=3 the **sixteen** possible walks on the four marked heights all occur: two rank-four maps, eight rank-three maps, six rank-two maps (rank is image size). Thus this marked K4 chart has no missing walk, though it has only half of the 32 abstract maps that preserve or exchange its two parity fibres. The walk rule holds at every cap; its sufficiency does not.

**Recursive fold theorem.** Let w be any walk on heights 0,...,H, with h+1 entries, to be realized by a driver word on the starting height interval 0,...,h (h<=H). A monotone walk is always realizable. A nonmonotone walk is realizable iff it has an interior fold axis c such that
```
w[c−j] = w[c+j] whenever both entries exist,
```
and its longer arm, read starting from c, is itself realizable on its smaller distance interval. This is an exact recursive membership test.

For necessity, before the first map that reduces the image diameter, every fold is outside or at the endpoints of the current image interval. It is therefore a translation or reflection on that interval, with no loss of rank. At the first diameter reduction the fold pairs initial heights equidistant from some interior integer c, so all subsequent maps agree on them. The distance arm records all values in the new consecutive image interval, starting at zero. For sufficiency, literally apply F_c, then the word for the longer arm; symmetry covers the short arm. A monotone decreasing target with output interval [L,L+h] is given by F_(L+h), and an increasing one by F_h followed by F_(L+h). Thus a realizing word can be built with at most h+2 folds. Testing all candidate axes by dynamic programming on substrings and their reversals is polynomial, since every recursive arm is a shorter substring up to reversal. 

The full-walk rule survives at caps 1,2,3,4, with counts 2,6,16,42. It first fails at cap 5: [0,1,2,1,2,3] has both parity fibres in the right places and every step has length one, but its only possible axes (the two turning sites) fail symmetry at distance two. Exact enumeration gives 98 attainable maps among 104 walks. Thus the K4 sufficiency itself has a sharp scope: at larger caps one must also keep a legitimate geometric first fold, not merely the parity chart and neighboring differences.

## Exact small-cap replay

```js
function semigroup(H){
 const ops=Array.from({length:H+1},(_,y)=>Array.from({length:H+1},(_,x)=>Math.abs(x-y)));
 const words=[ops[0]], seen=new Set([ops[0].join(",")]);
 for(let i=0;i<words.length;i++)for(const f of ops){
  const p=words[i].map(x=>f[x]),k=p.join(",");
  if(!seen.has(k)){seen.add(k);words.push(p);}
 }
 return seen;
}
function accepts(w){
 if(w.length<=2||Math.abs(w.at(-1)-w[0])===w.length-1)return true;
 for(let c=1;c<w.length-1;c++){
  const l=c,r=w.length-1-c;
  let good=true;for(let j=1;j<=Math.min(l,r);j++)if(w[c-j]!==w[c+j])good=false;
  if(good&&accepts(l>=r?w.slice(0,c+1).reverse():w.slice(c)))return true;
 }
 return false;
}
for(let H=1;H<=9;H++){
 const S=semigroup(H);
 function walk(w){
  if(w.length===H+1){
   if(accepts(w)!==S.has(w.join(",")))throw Error([H,w]);
   return;
  }
  for(const d of [-1,1]){const x=w.at(-1)+d;if(x>=0&&x<=H)walk(w.concat(x));}
 }
 for(let x=0;x<=H;x++)walk([x]);
 if(H<=5&&S.size!==[0,2,6,16,42,98][H])throw Error([H,S.size]);
}
```
