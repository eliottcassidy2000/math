# Program arbitrary finite switch interactions into the singular series, while one cut erases all switch bits

The [short cap-ten cube](https://github.com/eliottcassidy2000/math/commit/3c891055db34e56408779bee2dde135a13ee34e7) exhibits a nontrivial third interaction. The [joint wheel formula](https://github.com/eliottcassidy2000/math/commit/509e8ece96d6cceab0ca6cac125811b3e89031ee) explains how wheel requests share bits. Here is an exact converse construction, with **no fixed raw gap cap**. It makes arbitrary prescribed interactions appear at distinct marked primes, without accidental interaction factors at any other prime.

Choose m independent binary switches. For each of finitely many nonempty subsets S of those switches, one may prescribe a bit pattern c_S (or choose several patterns on the same S, treating them as distinct requests). Give each request a distinct prime q>16. There is a finite family of 2^m distinct increasing even-offset tapes, all with the same first absolute-difference row of normalized gaps, such that its whole union is admissible. Its singular series, up to a constant common to all settings, is exactly

    product over requests (q−5)/(q−6) raised to [x restricted to S equals c_S].

This is an arithmetic weighing of a finite family, not simultaneous realization of its corners as consecutive primes.

## Local eraser

Use m disjoint boxes, each with five labels drawn from

    a + h · {0,4,6 or 10,12,16},    h positive.

The two alternatives swap the two inner gaps 2h and 6h, between exterior gaps both 4h. In the normalized gap tape the three differences at this block are (h,2h,h) in either setting. The neighboring filler gaps are fixed, so the whole first row forgets every switch. Put an additional fixed label beyond all boxes. Bases and that label will be chosen even so the normalized gaps are integers.

## Program the wheel and remove all unintended factors

At a target prime q for pattern c_S, choose the boxes as follows, in congruences:
- If j is outside S, take a_j=0 and h_j=0 modulo q. The entire box hits only 0.
- If the requested bit is 0 (the 6 choice), take a_j=0, h_j=1.
- If the requested bit is 1 (the 10 choice), take a_j=16, h_j=−1.

The two active types both have fixed residues {0,4,12,16}. In both, the requested choice hits 6 and the other hits 10. Put the extra fixed label at residue 6. Thus five residues are always covered, and 10 is also covered iff the pattern fails. Since q>16, they are distinct and the union remains admissible at q. Choose all h_j positive and choose the a_j and extra fixed label even and suitably far apart by CRT.

Let L be the span of this initial entire union. Now dilate all offsets by the product of the primes ≤L *other than the target primes*. At every such nontarget prime all offsets collapse to the same residue. At primes >L, dilation is invertible and distinct original offsets were already distinct residues, so the count is again constant across settings. At each target prime dilation is invertible, preserving the programmed count. Therefore the whole dilated union is admissible and all varying factors are exactly the intended q factors. This uses the ordinary [prime-tuple singular series](https://annals.math.princeton.edu/wp-content/uploads/annals-v170-n2-p10-p.pdf#page=5); each corner has the same number of labels. Dilation multiplies the first differences of normalized gaps by the dilation factor and does not restore the erased bits.

**In particular:** for any m choose one target q=17 requesting all ones on all m switches. Every other corner then has the same weight, and the all-ones corner is heavier by exactly **12/11**. The full m-fold multiplicative interaction is 12/11, not 1. Any factorization using only factors on proper subsets would cancel in that alternating product. The interaction order can therefore grow arbitrarily with *no increase in erasure depth*. This differs from the fixed-cap-ten extremum: the CRT placement and dilation do increase raw gaps.

## Small replay

This programs three independent primes and tests all eight settings before uniform dilation; the argument above proves what uniform dilation does to the nontarget factors.

```js
const qs=[17,19,23], patterns=[[1,0,1],[0,null,1],[null,0,null]],m=3;
const Q=qs.reduce((a,b)=>a*b,1);
function CRT(R){for(let u=0;u<Q;u++)if(qs.every((q,i)=>u%q===R[i]))return u;throw Error("CRT");}
function ahead(u,end){if(u%2)u+=Q;while(u<=end)u+=2*Q;return u;}
let end=-1,boxes=[];
for(let j=0;j<m;j++){
 let h=CRT(patterns.map((c,i)=>c[j]===null?0:c[j]===0?1:qs[i]-1));if(!h)h=Q;
 const a=ahead(CRT(patterns.map(c=>c[j]===1?16:0)),end);
 boxes.push([a,h]);end=a+16*h;
}
const extra=ahead(6,end);
const w=Array.from({length:2**m},(_,bits)=>boxes.flatMap(([a,h],j)=>[0,4,bits>>j&1?10:6,12,16].map(x=>a+x*h)).concat(extra));
const check=(x,s)=>{if(!x)throw Error(s)};
const D=w=>{const g=w.slice(1).map((x,i)=>(x-w[i])/2-1);return g.slice(1).map((v,i)=>Math.abs(v-g[i])).join(",");};
check(new Set(w.map(D)).size===1,"entire first-difference row");
for(let bits=0;bits<w.length;bits++)for(const [i,q] of qs.entries()){
 const hit=patterns[i].every((b,j)=>b===null||b===((bits>>j)&1));
 check(q-new Set(w[bits].map(x=>x%q)).size===q-6+ +hit,"marked wheel");
}
const oracle=new Set(w.flat());
check(qs.every(q=>new Set([...oracle].map(x=>x%q)).size===6),"common wheel");

```
