# An optimal finite probe schedule for arbitrary Rule 90 states

Read the [snapshot atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/a8227a62bb3168ebb1fa1e8f1f6ac3ed683c4b7b/abstract-concepts/selfridge-two-round-fixed-probe-minimum.md) for promised arithmetic states, and [Hardy's reflection graph](https://github.com/eliottcassidy2000/math/commit/3ef74465e505fb792aea60e3d77344a882735478) for arbitrary seeds. The latter gives an exact test for a specified schedule. Here is a schedule attaining the information lower bound simultaneously in the number of sites and total observations.

**Theorem.** Let n≥2 and h≥1. Each chosen site can be observed only consecutively from time 0, with at most h observations there. The minimum number of sites for arbitrary binary seed recovery on an n-cell Rule 90 ring is
```
max(2, ceil(n/h)).
```
At this minimum number of sites exactly n observations suffice. If every prefix is required to have identical length h, simply take the same sites and ignore excess observations. The same statements hold for Rule 150 and, over any field, for the reflecting nearest-neighbor rule T=a(S+S⁻¹)+bI with a nonzero. In that case observations and lower bounds count field elements.

**Proof.** There are n independent seed coordinates, so fewer than n scalar observations never suffice. One site also never suffices on n≥3, since reflection about that site is a symmetry and changes some seeds without changing their entire time trace. On n=2 the two shifts coincide, so each trace depends only on the initial value at its own site. Thus the stated site lower bound holds.

At a probe p, eliminating already-known lower rows from the time-j row gives the sum of the values at p−j and p+j (divide by the nonzero a^j in the general rule). This is the prefix observation rule from the reflection graph; equivalently it follows by induction on the largest Laurent exponent. A new anchor placed immediately to the right of a known interval now extends that interval by e places using e observations: time zero reads the anchor, and each later reflected pair has its left member inside the known interval as long as e−1 does not exceed its length.

If h=1, read every site. Otherwise start with adjacent probes 0 and 1. With h reads at both they recover the interval [1−h,h] of length 2h: at time j, reflection about 0 recovers −j using j, and reflection about 1 recovers j+1 using 1−j. If n≤2h, stop the two prefixes at floor(n/2) and ceil(n/2), assigning the extra read, if any, to site 1. If n>2h, put anchors at h+1,2h+1,…, each with h observations except possibly the last one, whose length is the number of still unknown cells. The extension step proves by induction that this decodes a length-n interval of lifts, hence all n residues. All chosen sites are distinct modulo n, and the total observation count is exactly n. The construction is fixed in advance and does not fit a schedule to the observed values.

For n=36 with three observations allowed at each site, twelve sites recover every arbitrary seed using 36 scalar readings. This does not contradict the thirteen **single-snapshot** probes for the 144 valid Selfridge masks, or the eight probes when their snapshot may be queried adaptively. These are different information models.

## Binary reflection replay

```js
function plan(n,h){
 if(n===1)return [[0,1]];
 if(h===1)return Array.from({length:n},(_,i)=>[i,1]);
 if(n<=2*h)return [[0,Math.floor(n/2)],[1,Math.ceil(n/2)]];
 const P=[[0,h],[1,h]];
 for(let used=2*h;used<n;used+=h)P.push([used-h+1,Math.min(h,n-used)]);
 return P;
}
for(let n=1;n<=200;n++)for(let h=1;h<=32;h++){
 const P=plan(n,h),mark=n,pa=Array.from({length:n+1},(_,i)=>i);
 const f=i=>{while(i!==pa[i]){pa[i]=pa[pa[i]];i=pa[i];}return i;};
 const U=(x,y)=>{pa[f(x)]=f(y);};
 if(P.length!==(n===1?1:Math.max(2,Math.ceil(n/h)))||new Set(P.map(a=>a[0])).size!==P.length||P.reduce((a,z)=>a+z[1],0)!==n)throw Error([n,h,P]);
 for(const [p,k] of P){
  if(p>=n||k>h)throw Error([p,k]);U(p,mark);
  for(let j=1;j<k;j++)U(((p-j)%n+n)%n,(p+j)%n);
 }
 if(pa.some((_,i)=>f(i)!==f(mark)))throw Error([n,h]);
}
```
