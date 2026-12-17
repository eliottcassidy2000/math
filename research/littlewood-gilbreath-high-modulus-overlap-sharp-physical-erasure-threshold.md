# Fourteen physical erasures are needed to halve the high-modulus hull slope

Let (M) be a positive multiple of (31\#) and keep the [high-modulus five-gram family](https://github.com/eliottcassidy2000/math/blob/8689208f20ee9f145b8b144326f138a0c204e422/research/littlewood-gilbreath-fivegram-sharp-hull-high-modulus.md) **fixed before erasure**. Each original tape prescribes 16 prime sites and its two endpoints are trusted. Place both windows on one line. Now allow erasing prescribed interior sites separately in each tape, then require the retained sites to agree on the overlap and their translated union to pass every prime wheel. An erased common site costs two if both tapes prescribed it. This is a geometric relaxation of the certified windows, not missing reports of an otherwise known site, and not a new ambiguity in the shortened gram records.

There is a **sharp transition from slope 4 to slope 2 at 14 erasures**. With fewer than 14, the minimum enclosing span is (4M+O(1)), uniformly as (M) grows through the stipulated multiples. At 14, the minimum is **(2M+302)**, achieved with (x=M+2), tail (z=13), and the depth-6 tape first, the depth-5 tape starting 90 later. The earlier tape loses six interior sites and the later tape eight. In particular, a budget of at most seven per tape cannot achieve slope 2. This complements the [single-site touching-wheel erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/bf9022fa498dec58a73fe09770f9990b4dc4d84a/research/gilbreath-touching-wheel-one-erasure-exact-bank.md): a single lost site can change the short-touch constant but cannot halve the span scale.

## Exact reduction

The unchanged family has (x=2+kM), (k\ge1), and width (L=2x+182+2z). Separate a *compressed* placement, with shift (0<h<2x+62), from the rest. In the latter case the enclosing span is at least (4x+246). In the compressed case the start of the later tape is still prescribed, so must already be prescribed by the earlier tape; deletion cannot insert a site. The first prescribed site after either long gap has offset at least (2x+62). Thus (h) must be an earlier prefix site, so (h\le122). The earlier endpoint (L) is still prescribed and must occur in the later tape. It cannot be its last site (L+h), and every other site there is at most (h+2x+182). Hence (2z\le h\le122). The resulting finite box contains 51 oriented placements meeting both endpoint constraints, with (1\le z\le61). All equality and overlap relations in this box are unchanged for the allowed (x): equal slopes compare bounded constants, and different slopes differ by at least (2x). The wheel tests are also unchanged since (x\equiv2\pmod{31\#}).

For each placement first delete every site demanded by just one tape in the overlap. This is mandatory. If the resulting union fills all classes at (p), at least one whole residue class at (p) must be erased, unless it contains a protected endpoint. Branch on the possible residue classes; deleting a site in the overlap erases both copies. The integer work is tiny: the best budget is 14, and the unique placement at this budget needs only the mandatory deletions. Without the wheel check the minimum is 10, at tail 1 and shift 122 with the same orientation; that candidate still fills both mod 3 and mod 5. For the 14-erasure winner the span is (2x+298). It is minimized at (x=M+2), and for (M\ge31\#) every noncompressed placement is longer. For smaller erasure budgets the original clean construction supplies the matching upper slope 4.

This is a statement about physical site marks, which can be redundant only when the intervals are kept fixed. It does not claim either erased tape is an actual consecutive-prime record.

## Replay

```js
const ps=[2,3,5,7,11,13,17,19,23,29,31], W=ps.reduce((a,b)=>a*b,1),x=W+2;
const off=w=>{let s=0;return [0,...w.map(v=>s+=2*v)]};
const T=z=>[[1,2,4,8,16,x,4,8,16,2,4,8,16,2,z],
            [1,2,4,8,16,2,4,8,16,x,4,8,16,2,z]].map(off);
let best=14,win=new Set(),min0=99,seen=0;
for(let z=1;z<=61;z++)for(let flip=0;flip<2;flip++){
 let [A,B]=T(z);if(flip)[A,B]=[B,A];const L=A.at(-1);
 for(let h of A.filter(s=>s>0&&s<2*x+62)){
  const Z=B.map(s=>s+h);if(!Z.includes(L))continue;seen++;
  const X=A.filter(s=>s>=h&&!Z.includes(s)),Y=Z.filter(s=>s<=L&&!A.includes(s));
  min0=Math.min(min0,X.length+Y.length);
  const C=A.filter(s=>!X.includes(s)),D=Z.filter(s=>!Y.includes(s)),end=new Set([0,h,L,L+h]);
  function go(U,a,b){
   if(a+b>best)return;
   const p=ps.find(p=>new Set(U.map(s=>s%p)).size===p);
   if(!p){if(a+b<best){best=a+b;win.clear();}
      win.add([z,h,flip,a,b].join());return;}
   for(let q=0;q<p;q++){
    const S=U.filter(s=>s%p===q);if(S.some(s=>end.has(s)))continue;
    go(U.filter(s=>!S.includes(s)),a+S.filter(s=>C.includes(s)).length,b+S.filter(s=>D.includes(s)).length);
   }
  }
  go([...new Set([...C,...D])],X.length,Y.length);
 }
}
if(seen!==51||min0!==10||best!==14||String([...win])!=="13,90,1,6,8")throw Error("erasure census");
```
