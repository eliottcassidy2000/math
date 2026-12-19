# Keep the difference direction in a Gilbreath residue-toll audit

2026-12-19. In the [sibling-toll residue observer](https://github.com/eliottcassidy2000/abstract-structures/blob/67f8caffc02bf1f1275035c6d1fdc221cf08fe44/abstract-concepts/gilbreath-residue-colored-sibling-toll-path-observer.md), the left-wall audit uses upper bounds on measured residue-colored half-gap rows. One can improve it without reading another bit: do not use a backward edge whose signed residue difference does not match the child's reported residue.

Let parents have canonical colors a,b modulo M and upper bounds U,V in those classes. Let the child's color be c. Take the maximum of

    U−b, allowed only if a−b ≡ c mod M;
    V−a, allowed only if b−a ≡ c mod M,

and ignore a negative candidate. The true orientation contributes a nonnegative candidate and gives a valid upper bound. Every remaining candidate already has the child's color. Moreover each candidate is individually achievable if the only constraints on the two parents are their independent residue intervals: set the selected larger parent to its upper bound and the sibling to its canonical residue. Thus this is the exact one-gate upper bound in that relaxed model; overlaps among ancestral cones may still prevent tightness globally.

This bound is never weaker than taking the unrestricted maximum and rounding down to c. A candidate whose orientation is rejected cannot be repaired by round-down; its actual allowable differences are in the other residue class. With M=2 there is no direction filter. With M=4 every odd child has exactly one orientation, while an even child has both. More generally the only two-orientation case is 2c=0 mod M. This derives the directed path choices from the three colors, with no additional orientation measurement.

**Replay on the same 8,192 prime half-gaps.** At modulus 4 the observer now certifies **4,472 of 8,191** later left-wall depths, up from **3,188**. The bound strictly improves at 1,514 depths even though the maximum upper bound remains 13. Modulus 2 still certifies only 11; modulus 8 still certifies all 8,191 on this input. The colors above parity were taken from the genuine integer fold, not derived from primality. No unconditional Gilbreath conclusion follows. The next proof obligation is to constrain the directed low-toll paths without having the interior colors in advance.

```js
(() => {
const K=8192,nMax=90000,comp=new Uint8Array(nMax),p=[];
for(let n=2;n<nMax&&p.length<K+2;n++)if(!comp[n]){
 p.push(n);if(n*n<nMax)for(let j=n*n;j<nMax;j+=n)comp[j]=1;
}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2));
const mod=[2,4,8,16], upper=mod.map(()=>a.slice()), plain=mod.map(()=>a.slice());
const counts=mod.map(()=>0), bases=mod.map(()=>0), max=mod.map(()=>0), strict=mod.map(()=>0);
for(let t=1;t<K;t++)for(let i=0;i<K-t;i++){
 const x=a[i],y=a[i+1],h=Math.abs(x-y);
 for(let j=0;j<mod.length;j++){
   const mask=mod[j]-1,U=upper[j],V=plain[j],c=h&mask,u=x&mask,v=y&mask;
   const up=Math.max(U[i]-v,U[i+1]-u), vp=Math.max(V[i]-v,V[i+1]-u);
   const z=Math.max(((u-v)&mask)===c?U[i]-v:-1,((v-u)&mask)===c?U[i+1]-u:-1);
   U[i]=z;V[i]=vp-((vp-h)&mask);
   if(z<h||z>V[i]||((z-h)&mask))throw Error([t,i,j,z,h]);
   if(!i){counts[j]+=+(z<=1);bases[j]+=+(V[i]<=1);max[j]=Math.max(max[j],z);strict[j]+=+(z<V[i]);}
 }
 a[i]=h;
}
if(p.at(-1)!==84053||counts.join()!=="11,4472,8191,8191"||
 bases.join()!=="11,3188,8191,8191"||max.join()!=="33,13,1,1"||
 strict.join()!=="0,1514,0,0")throw Error("observer census");
})();
```
