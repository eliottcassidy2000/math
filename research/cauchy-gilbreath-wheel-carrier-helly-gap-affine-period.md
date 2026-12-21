# The wheel carrier's fixed-phase obstruction number is affine periodic in the gap cap

Extend [the cap-five fixed-phase result](https://github.com/eliottcassidy2000/math/blob/8f55902cee74d3f09ba5482895fe5ccae86e6dce/research/shannon-gilbreath-cap-five-global-prime-compatibility-flag-complex.md) to every gap cap and every finite frame. Fix an odd periodic wheel W, let J be its largest half-offset gap, and let H(g) be the maximum, over finite frames having an old cap-g carrier, of the number of named prime phases needed to witness a failure. The maximum permits arbitrary new odd primes and phases. If all failures are vacuous use 0; otherwise include the one-phase possibility of losing a pinned endpoint.

A minimal interior separator is exactly a pair of legal boundary sites a,b with b-a>g such that **every** old allowed site between them is within g of both endpoints. Indeed, deleting all these interior sites leaves a fatal gap, and keeping even one bridges it. Conversely, select an actual fatal gap in the surviving carrier and minimize its deleted interior; for any inclusion-minimal obstruction of the site system, restoring any one deleted site must bridge the gap. In a larger frame the old sites outside that gap can be restored, which cannot hurt. Each site of a minimal separator can be assigned to one phase that deletes it, so the maximal separator size is an upper bound on the phase witness size. It is sharp across frames: choose [a,b] and distinct fresh primes larger than W and b-a, with one phase killing each interior site and none of the others.

Let alpha(a) be the forward gap from a and beta(b) the backward gap to b. Write b=a+g+d. The criterion becomes
```
1 <= d <= min(alpha(a), beta(b))
```
with b legal and a nonempty interior. Thus only d<=J and one period of a need be tested, even for large g.

For g>=J, a pair satisfying the test always has a nonempty interior. Replacing g by g+W sends b to b+W and keeps both gap tests unchanged, while adding exactly phi(W) interior sites. Therefore the **sharp** law is H(g+W)=H(g)+phi(W) for g>=J. No probabilistic assumption is used. It is an interval-separator count, not an entropy bound about observed fourth-row words.

For W=1155, J=7 and phi(W)=480. The exact budgets at caps 5 through 11 are **3,4,4,4,5,5,5**. At cap 6 the original span-625 frame attains four with boundary offsets 205 and 213: its interior old sites there are 207,208,210,211. Assign four separate large primes to those sites (each chosen prime exceeds the full half-span 625). Together their phases cut the carrier, while any three leave at least one bridge and all sites outside the cut. This contrasts a sharp four-phase requirement with the three-phase result at cap five. It does not show a four-prime obstruction when the phases can be chosen freely, and does not certify prime adjacency.

```js
const W=1155,ok=s=>[3,5,7,11].every(p=>(1+2*s)%p);
const A=Array.from({length:3*W+20},(_,s)=>s).filter(ok);
const ix=new Map(A.map((s,i)=>[s,i])),N=A.filter(s=>s<W);
const J=Math.max(...N.map((s,i)=>A[i+1]-s));
function H(g){
 let b=0;
 for(let i=0;i<N.length;i++)for(let d=1;d<=A[i+1]-A[i];d++){
  const r=A[i]+g+d,j=ix.get(r);
  if(j!==undefined&&j>=i+2&&r-A[j-1]>=d)b=Math.max(b,j-i-1);
 }
 return b;
}
if(N.length!==480||J!==7)throw Error("wheel");
if(Array.from({length:26},(_,i)=>H(i+5)).join()!=="3,4,4,4,5,5,5,6,6,7,8,8,9,9,9,10,10,10,11,12,12,12,13,13,14,14")throw Error("small caps");
for(let g=7;g<=W+6;g++)if(H(g+W)!==H(g)+480)throw Error("period "+g);
const B=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(p=>(527+2*s)%p));
if(B.filter(s=>s>=205&&s<=213).join()!=="205,207,208,210,211,213")throw Error("cap-six witness");
```
