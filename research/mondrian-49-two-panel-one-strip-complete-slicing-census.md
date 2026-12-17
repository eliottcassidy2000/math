# The 49-tile repair is sharp in side length within the two-panel slicing grammar

The [one-strip perfect square](https://github.com/eliottcassidy2000/math/blob/2ed8ba1af416883384c00f5a7983ae5ae952598a/research/mondrian-24-two-copy-obstruction-and-single-strip-square-repair.md) has integer side 217,324,800. This is the **minimum integer side over all full-cut splittings with two leaves equal to affine copies of the marked 24-pattern and one single-rectangle leaf**. In particular a strip inside one panel subtree rather than above both panels cannot beat it.

There are two tree types up to interchanging children: ((panel,panel),strip) and ((panel,strip),panel). Each cut is horizontal or vertical, and each panel has two orientations up to reflections. Of the resulting 32 marked choices, exactly 14 give a perfect square. Their least integer side lengths are:

| Side | Count of marked choices |
|---:|---:|
|217,324,800|8|
|434,649,600|4|
|5,433,120,000|2|

This is a classification inside the named grammar only, not a minimum among all 49-tile squares. To see why the rational width calculation is exact, normalize the host to a unit square. A cut splits area in the ratio of the leaf tile counts; a vertical cut thus scales widths by those ratios, and a horizontal cut leaves widths unchanged. Every final tile area is 1/49, so its height is 1/(49w). Distinct widths exclude orientation-preserving congruence, and wᵢwⱼ≠1/49 excludes rotation, including i=j for squares. Clearing denominators of all widths and heights is necessary and sufficient: tile origins are sums of widths along a horizontal slice and heights along a vertical slice.

Replay: let `rows` contain the integer coordinate rows from the linked source.
```js
const g=(a,b)=>b?g(b,a%b):a;
const f=(a,b)=>{let d=g(a,b);return [a/d,b/d];},mul=([a,b],[c,d])=>f(a*c,b*d);
const A=[rows.map(r=>f(BigInt(r[3]),16128n)),rows.map(r=>f(BigInt(r[4]),13200n))],S=[[1n,1n]];
function cut(P,Q,v){
 let n=BigInt(P.length),m=BigInt(Q.length);
 return v?[...P.map(x=>mul(x,f(n,n+m))),...Q.map(x=>mul(x,f(m,n+m)))]:[...P,...Q];
}
const sizes={};
for(const t of [0,1])for(const h of [0,1])for(const l of [0,1])for(const a of [0,1])for(const b of [0,1]){
 const X=t?cut(cut(A[a],S,l),A[b],h):cut(cut(A[a],A[b],l),S,h);
 const Y=X.map(([u,v])=>f(v,49n*u)),K=new Set(X.map(String));
 if(K.size!==49||Y.some(y=>K.has(String(y))))continue;
 let d=[...X,...Y].map(x=>x[1]).reduce((a,b)=>a/g(a,b)*b);
 sizes[String(d)]=(sizes[String(d)]??0)+1;
}
if(JSON.stringify(sizes)!=='{"217324800":8,"434649600":4,"5433120000":2}')throw Error("slicing census");
```
