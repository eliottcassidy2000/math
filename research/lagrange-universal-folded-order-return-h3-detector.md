# An all-order integral detector for the cyclic opposite-return class

**The matched-triple class is primitive for every pair of cyclic opposite shores of size 2m+1, m≥2.** Below m vertex deletions the same class remains in every inclusion image. At exactly m deletions it remains in every image except the 2(2m+1) cards which delete one consecutive m-block on a single shore. On those exceptional cards the detector is identically zero. This is an exact image law for the distinguished class, not a claim that no other homology exists in the kernel of the detector.

## Folded order types

Use the matched label i on both shores, with the B orientation the converse of A. For N=2m+1 define the folded coordinate h(i)=2i mod N and a half-bit e(i)=floor(2i/N). Since N is odd, e(i)=h(i) mod 2. Among distinct labels, the A arc points in increasing h order when the bits are equal and decreasing h order when the bits differ. The B arc reverses that rule. The cross orientation depends only on whether the labels coincide: the matched arc is a return, every other one goes forward.

Encode a word of vertices by its sequence of shore, half-bit and *rank of the folded coordinate among the distinct labels in the word*. Retain equal labels across shores; only consecutive repeats of the same vertex are irregular. The ordinary signed boundary is well-defined on the free groups on these types: delete a letter, drop irregular faces, and standardize the remaining folded ranks. Thus word-to-type is a chain map on raw regular chains. The type determines whether the word is an allowed path, so the same map also takes cycles to invariant type cycles. This is a chain map to a formal type complex, not a vertex map to a smaller tournament.

For at most five distinct labels, every ordered list of half-bits is realizable at N=11: greedily choose increasing integers with the specified parities from 0,…,9. Equalities are carried by reusing the same label. Thus all allowed 4-path boundary types at every N are contained in this **single** finite calibration, with no large-N inference from an observed sequence.

## The certificate

Let D₃,D₄ have allowed type columns and all regular type rows; let F₄ retain the forbidden rows of D₄. Exact unit-pivot ranks in the universal calibration are
`|A₃|=752, rank D₃=359, rank D₄=4028, rank F₄=3636.`
The resulting integral type H₃ is ℤ. The 21-term opposite-matched-triple seed has the same projected boundary residual at every directed triple of the calibration (55 tests), and that residual has a coordinate +1. In the replay the residual is `{1574:−1,1666:−1,1670:1,2086:1,16962:−1,34342:1,34434:1}`. A unit coordinate gives a functional on raw 3-types that kills all raw allowed 4-path boundaries.

Every matched directed triple of any cyclic shore pair has a type realized in the calibration, with its cyclic orientation as in the seed. Thus its projected class evaluates to +1. The induced integral functional splits off ℤ in the actual H₃, so this gives all-order primitivity independent of the actual parent's possibly larger rank. The preceding [one-tick transport](https://github.com/eliottcassidy2000/math/commit/55478830f2a5970636f4d91efaf984e0bdd51045) identifies these normalized seed cycles as the same class in the actual H₃, not merely in the type quotient. The same note supplies the five-label repair for mixed cards at m deletions. In each local repaired board the lift is homologous, up to sign, to one of its directed-triple generators in the complete ten-board, so the common class survives.

## Why the exceptional cards really miss the class

For the representative deleting A labels 0,…,m−1, each surviving A label has half-bit 1 except the label m, whose half-bit is 0 and whose fold coordinate N−1 is maximal. The B shore is unrestricted. Every allowed 4-path type from this card is calibrated by the N=11 card deleting A labels 0,…,4: assign any low-half A label to coordinate 10 and put the remaining labels greedily in 0,…,9; if there is no low-half A label, only the greedy step is needed. The same also realizes every lower-degree type. Conversely this calibration consists exactly of those types. The restricted type ranks are
`|A₃|=325, rank D₃=182, rank D₄=1473, rank F₄=1330.`
Hence restricted integral type H₃ is zero, including torsion. All actual card cycles map to zero in this type H₃ and therefore to zero under the common detector. The distinguished class, whose value is +1, cannot be in the actual inclusion image. Rotate or apply shore-swapping converse to cover the other exceptional cards. This does not exclude other fine classes invisible to the type map.

In both checks the formula is `|A₃|−rank D₃−rank D₄+rank F₄`. Raw D₄'s image is saturated by the certified unit pivots, so its intersection with allowed cycle chains is saturated. The proof therefore does not replace an integral statement by a rational rank comparison.

Archive lenses: [literal boundary subspaces](https://github.com/eliottcassidy2000/math/commit/731b1f75b71ae0d398f06a2d234db88d76788871), [star span versus a narrower path quotient](https://github.com/eliottcassidy2000/math/commit/0c97276f73690ce0661c8baa30eeb310c4c7e1cd), and [variable Euler–Hamilton quotients](https://github.com/eliottcassidy2000/math/commit/b929bacd9a05f85a87390e8e0bcb197a8696b76b). Here the quotient is justified by a finite realization theorem before taking a rank.

## Exact replay

```js
function run(n,z0,del=[],triangle=true){
const V=Array.from({length:2*n},(_,i)=>i).filter(i=>!del.includes(i)), E=(i,j)=>i!==j&&((i<n)===(j<n)?(i<n?(j-i+n)%n<=(n-1)/2:(i-j+n)%n<=(n-1)/2):i<n?j-n!==i:i-n===j);
const enc=w=>{
const folded=w.map(x=>(2*(x%n))%n), levels=[...new Set(folded)].sort((a,b)=>a-b);
return w.reduce((a,x,i)=>16*a+4*levels.indexOf(folded[i])+2*(x>=n)+(2*(x%n)>=n),0);};
const bnd=w=>w.flatMap((x,i)=>{const q=w.filter((_,j)=>i!==j);return q.some((v,j)=>j&&v===q[j-1])?[]:[[enc(q),i%2?-1:1,q.every((v,j)=>!j||E(q[j-1],v))]]});
const nei=Array.from({length:2*n},(_,i)=>V.filter(j=>E(i,j)));
const P=k=>{let S=V.map(a=>[a]);for(let i=0;i<k;i++)S=S.flatMap(w=>nei[w.at(-1)].map(v=>[...w,v]));return S;};
const make=(W,F=false)=>{let b=[],idx=new Map(),late=[];function elim(v){
for(;;){let k=Infinity;for(const i of v.keys()){let j=idx.get(i);if(j!==undefined&&j<k)k=j;}if(k===Infinity)return v;let [x,Y]=b[k],c=v.get(x);for(let[j,s]of Y){let y=(v.get(j)||0)-c*s;if(!Number.isSafeInteger(y))throw Error('overflow');y?v.set(j,y):v.delete(j);}}
}function insert(v){elim(v);if(!v.size)return 0;let p=[...v].find(([i,a])=>Math.abs(a)===1);if(!p)return 2;let [i,a]=p;if(a<0)for(let [i,k] of v)v.set(i,-k);idx.set(i,b.length);b.push([i,v]);return 1;}
for(let w of W){let c=new Map();for(let [i,a,g] of bnd(w)){if(F&&g)continue;let y=(c.get(i)||0)+a;y?c.set(i,y):c.delete(i);}if(insert(c)===2)late.push(c);}
for(let go=true;go;){go=false;for(let i=late.length-1;i>=0;i--){let r=insert(late[i]);if(r!==2){late.splice(i,1);if(r)go=true;}}}
if(late.length)throw Error("nonunit");return {rank:b.length,elim};};
let Q=P(4),D=make(Q),F=make(Q,true),S=P(3),R=make(S);
let seen=new Map(),c=0;
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let d=b+1;d<n;d++)if(triangle&&V.includes(a)&&V.includes(b)&&V.includes(d)&&E(a,b)&&E(b,d)&&E(d,a)){
const day={1:a,2:b,4:d,6:n+a,7:n+b,9:n+d};
const Z=new Map();for(let [x,a] of z0){const p=enc([...x].map(s=>day[s]));let z=(Z.get(p)||0)+a;z?Z.set(p,z):Z.delete(p);}const v=D.elim(Z);
let label=[...v].sort((a,b)=>a[0]-b[0]).join(";"); seen.set(label,(seen.get(label)||0)+1);c++;
}
return {n,rank:[new Set(S.map(enc)).size,R.rank,D.rank,F.rank],trip:c,images:[...seen]};
}
const seed=[["4769",1],["4729",-1],["4617",1],["4197",1],["4172",1],["1976",1],["4129",1],["1946",-1],["1246",1],["2697",1],["2617",-1],["2417",1],["2461",1],["1769",-1],["1269",1],["1729",1],["4697",-1],["2976",-1],["2476",1],["2946",1],["1294",1]];
const universal=run(11,seed,[],true);
const exceptional=run(11,seed,[0,1,2,3,4],false);
if(universal.rank.join()!=="752,359,4028,3636"||
    exceptional.rank.join()!=="325,182,1473,1330"||
    universal.trip!==55||universal.images.length!==1||
    universal.images[0][0].split(";").find(x=>x==="1670,1")===undefined)
  throw Error("certificate failed");
console.log(universal,exceptional);
```
