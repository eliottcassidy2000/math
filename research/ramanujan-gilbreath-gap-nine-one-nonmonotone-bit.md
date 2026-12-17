# One nonmonotone bit of gap 9 suffices at sharp four-gram width

Use the width-13 positive half-gap model with pinned first and last four letters and the four-gram inventory. Each candidate tape is prime-wheel admissible; the two starts need not agree. The bit below, calibrated once and for all rather than chosen from the record, distinguishes opposite first-failure depths. For the ninth half-gap x report

    1 if x is 8, 10 or 12,
      or x mod 15 is 1, 3 or 7 and x is not 2, 4 or 16;
    0 otherwise.

This is one bit, rather than the four symbols needed by a universal *ordered* quantizer. It is not a periodic function: finite exceptions matter. The [all-moduli obstruction](https://github.com/eliottcassidy2000/math/blob/70c37dbcafbe677a47eeea0730cc4de4464c2744/research/gilbreath-fourgram-gap-nine-no-periodic-read.md) rules out dropping all exceptions and using only a modular read. The [K4 among ordered bins](https://github.com/eliottcassidy2000/math/blob/b1d2a5fdd72c0fff4c1b1ca7709c4c6ea9fba8e4/research/gilbreath-slot-nine-quantizer-confusability-k4-and-binary-faults.md) is a quotient of the value-confusability graph and need not preserve its chromatic number.

## Exact reduction

Start with the [36 first-hit templates](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md). Each pair has a fixed candidate gap 9; the other is fixed or one free integer x. Testing modulo 3 and 5 independently, relaxing distinctness of symbolic letters modulo each prime, bounds free x by the following residue classes modulo 15:
    
    fixed candidate     possible free x mod 15
      2                   3
      4                   7
      8                   0, 9, 12
     10                   4
     16                   1

The possible fixed pairs are {4,10}, {6,8}, {6,12}, {8,12}. With the proposed bit the only collisions at distinct actual values are {8,12}. Assign those values literally in the templates. Each of the nine surviving formal instantiations has equal depth on both twelve-letter prefixes. If that depth is 12, the sets of thirteenth letters preserving the wall are identical by reverse absolute-difference inversion. This excludes the last pair at *every* height. The width-13 reply about ordered bins is correct; the improvement comes from changing the sensor, not weakening its ordered lower bound.

For one fault on the report, three independently computed/transmitted copies of this bit suffice and are sharp (distance three). More generally e wrong and s erased reports require exactly 2e+s+1 independent binary reports. Even if predicates must be formally distinct, change each copy at a different isolated integer (e.g. a positive 5 mod 15 site other than 5 if desired): none of these occurs on an edge of the distinction graph. This does not handle a fault in the shared underlying gap, or make dependent software copies independent.

Zero bits fail by the published shared-wheel witness for ninth gaps 6 and 8. The geometry here is the width-thirteen inverse fold; as in [Odlyzko's original bounded computation](https://www-users.cse.umn.edu/~odlyzko/doc/old/complete.html), a local check is not evidence for the entire prime wall. In particular no actual consecutive-prime ambiguity or Gilbreath proof follows.

## Replay

Run the linked template generator through the definition of keep and append the following. This tests all residue classes above the finite exceptions, and the exact 8/12 residual for any final gap.

```js
const bit=x=>+[8,10,12].includes(x) || +([1,3,7].includes(x%15)&&![2,4,16].includes(x));
function local(a,b,V,p,k=-1,x=0){
 const v=V.map(t=>t==null?null:t%p);if(k>=0)v[k]=x%p;
 const ok=w=>{let s=0,M=1;for(const i of w){s=(s+v[i])%p;M|=1<<s;}return M!==(1<<p)-1;};
 function go(i){if(i===v.length)return ok(a)&&ok(b);
  if(v[i]!=null)return go(i+1);
  for(let r=0;r<p;r++){v[i]=r;if(go(i+1)){v[i]=null;return true;}}v[i]=null;return false;}
 return go(0);
}
function h(w){let t=0;for(;w.length&&w[0]===1;t++)w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));return t;}
let residual=0;
for(const [a,b,V] of keep.values()){
 const A=a[8],B=b[8],k=V[A]==null?A:V[B]==null?B:-1;
 if(k>=0&&V[A]==null&&V[B]==null)throw Error("no anchor");
 const candidates=k<0?[0]:Array.from({length:31},(_,i)=>i+1);
 for(const x of candidates){
  const W=V.slice();if(k>=0){if(V.includes(x))continue;W[k]=x;}
  if(![3,5].every(p=>local(a,b,V,p,k,x)))continue;
  if(bit(W[A])!==bit(W[B]))continue;
  if([W[A],W[B]].sort((x,y)=>x-y).join()!=="8,12")throw Error("other pair");
  const u=a.slice(0,12).map(i=>W[i]),v=b.slice(0,12).map(i=>W[i]);
  if(u.includes(null)||v.includes(null)||h(u)!==h(v))throw Error("prefix");
  if(h(u)===12&&ex(u).sort((x,y)=>x-y).join()!==ex(v).sort((x,y)=>x-y).join())throw Error("tail");
  residual++;
 }
}
if(!residual)throw Error("missing residual check");
```
