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

## Sharp eventual period and the two forced exceptional values

Two independent simplifications found the same economical rule: return 1 on residues
{1,3,4,8} mod 15, flip actual 12 to 1 and actual 16 to 0 (see [independent proof](https://github.com/eliottcassidy2000/math/blob/c9d85f131681d2eba5387aa3207f4afbed0947c7/research/hardy-gilbreath-one-bit-nonmonotone-gap-nine-coloring.md)). The preceding residual replay also verifies that rule if substituted for bit.

**15 is the smallest eventual period** of any universal binary slot-9 sensor. And when the eventual period is 15, **12 and 16 must both be exceptions**. These are lower bounds even against completely arbitrary finite exception sets; the witnesses below require a shared wheel start.

Write L=111546435, the product of the odd primes through 23. In a witness with ninth-gap values a and b, replace every occurrence of its larger value b by b+L·t, t≥1. For the moving rows in the replay this gives compatible ambiguous records at every t: the deck identity is symbolic, the prime wheels through 23 see no change, and there are at most 28 sites in the union for every larger prime. Opposite first-hit depths along each ray are checked by formal affine folding on t≥1. Thus a witness a↔b gives a literal infinite progression of adjacent values for a.

Two anchor values joined to progressions b and c must have the same bit if gcd(m,L) divides b−c and the bit is eventually m-periodic. The progressions then hit a common residue mod m with arbitrarily large values, where finite exceptions cannot help. For m from 1 through 14 the possible gcd values are 1, 3, 5, 7, 11 and 13. In all cases this forces 4 and 10 to have the same bit, contradicting the literal 4↔10 witness:

| gcd | progressions inducing equal anchor bits |
|---|---|
| 1 or 3 | 4↔67 and 10↔79 |
| 5 | 4↔67 and 8↔27; 8↔69 and 10↔79 |
| 7 | 4↔97 and 8↔27; 8↔9 and 10↔79 |
| 11 | 4↔97 and 8↔9; 8↔69 and 10↔124 |
| 13 | 4↔97 and 10↔19 |

For m=15, the 16↔61 progression stays in 16's own residue class, forcing an exception at 16. The literal edges 6↔8 and 6↔12 force actual 8 and 12 to agree. The 8↔27 progression has residue 12, forcing actual 12 to disagree with its eventual residue color. These two arguments do not assume any particular bits assigned to the anchors.

```js
const rows=[["4,10",[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1]],["4,67",[1,2,4,8,16,2,4,8,67,8,16,2,4],[1,2,4,8,67,8,16,2,4,8,16,2,4]],["10,79",[1,2,4,8,10,8,10,8,79,8,10,8,1],[1,2,4,8,10,8,79,8,10,8,10,8,1]],["8,27",[1,2,4,8,10,8,10,8,27,10,8,10,2],[1,2,4,8,10,8,27,10,8,10,8,10,2]],["8,69",[1,2,4,8,10,8,10,8,69,10,8,10,2],[1,2,4,8,10,8,69,10,8,10,8,10,2]],["4,97",[1,2,4,8,16,2,4,8,97,8,16,2,4],[1,2,4,8,97,8,16,2,4,8,16,2,4]],["8,9",[1,2,4,8,10,8,10,8,9,10,8,10,8],[1,2,4,8,10,8,9,10,8,10,8,10,8]],["10,124",[1,2,4,8,10,8,10,8,124,8,10,8,4],[1,2,4,8,10,8,124,8,10,8,10,8,4]],["10,19",[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4]],["16,61",[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1]],["6,12",[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40]],["6,8",[1,2,4,8,6,6,6,85,8,6,6,85,2],[1,2,4,8,6,6,85,8,6,6,6,85,2]]];
const L=111546435, P=[2,3,5,7,11,13,17,19,23];
const deck=w=>JSON.stringify([w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()]);
function depth(w){let i=0;while(w.length&&w[0]===1){i++;w=w.slice(1).map((x,j)=>Math.abs(x-w[j]));}return i;}
function affineDepth(w,b){
 let v=w.map(x=>[x===b?L:0,x]),d=0;
 while(v.length){
   const [a,c]=v[0];
   if(a===0&&c!==1)return d;
   if(a!==0){if((a+c-1)*a<=0)throw Error("wall root");return d;}
   d++;
   v=v.slice(1).map(([u,z],j)=>{let s=u-v[j][0],p=z-v[j][1];
    const k=Math.sign(s+p)||Math.sign(s);if(k*s<0)throw Error("sign changes");
    return [k*s,k*p];});
 }
 return d;
}
const forever=[];
for(const [k,u,v] of rows){
 const [a,b]=k.split(",").map(Number);
 if([u[8],v[8]].sort((a,b)=>a-b).join()!==k||deck(u)!==deck(v)||depth(u)===depth(v))throw Error("pair");
 const offs=w=>w.reduce((s,x)=>[...s,s.at(-1)+2*x],[0]);
 const X=offs(u).concat(offs(v));
 if(P.some(p=>new Set(X.map(x=>x%p)).size===p))throw Error("wheel");
 if(["4,10","6,12","6,8"].includes(k))continue;
 if(affineDepth(u,b)===affineDepth(v,b))throw Error("no infinite edge");
 forever.push([a,b]);
}
if(forever.length!==9)throw Error("ray count");
```
