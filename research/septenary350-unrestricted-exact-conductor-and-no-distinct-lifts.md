# Both 350-row Fano carriers keep the exact same scale set after dropping symmetry

For each of the two [named 350-permutation supports](https://github.com/eliottcassidy2000/math/blob/e9ceec3e76455d11c23a6b42d7cacaf08b1277a6/research/septenary39-target-specific-cofinite-carriers-350.md), the nonnegative integer scales, **with no symmetry requirement**, are exactly
```
7, 13, 14, 16, 20, 21, and every integer at least 23.
```
Repetitions are allowed here. The first scale and conductor therefore do not change when order-21 symmetry is dropped. **Neither support admits a distinct-row lift at any positive scale**, even asymmetrically. At scale seven any bank repeats at least 25 rows, where the number of repeats is total weight minus distinct support size. The unrestricted 5,040-row carrier is not being tested.

## The orbit norm preserves a stricter integer mark than averaging

The [order-21 conductor theorem](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md) already supplies the listed scales by invariant banks. Suppose instead there is any nonnegative integral bank x at scale s on one of these two supports. Sum its 21 translates by the normalizer. The new bank is invariant at scale 21s. On a normalizer orbit O its per-row weight is
```
a_O = (21/|O|) Σ_(row in O) x_row.
```
Consequently a_O·|O| must be divisible by 21; its quotient is the original orbit total. Imposing this extra divisibility on the exact three-coordinate reduction leaves only the following scales at most 22. On both carriers the numbers of surviving profiles are the same:

| Scale s | 7 | 13 | 14 | 16 | 20 | 21 |
|---|---:|---:|---:|---:|---:|---:|
| Necessary orbit profiles | 8 | 8 | 15 | 1 | 15 | 22 |

This is enough to exclude every omitted scale because every s≥23 already has an invariant construction. The proof does not assume that a general passing orbit profile lifts; it only uses the norm as a necessary test on missing scales. This is the same mechanism as [Lambert's norm divisibility on the 490-row pools](https://github.com/eliottcassidy2000/abstract-structures/blob/19ba685b77487e4d856a84194784b2235abc736e/abstract-concepts/septenary39-orbit-norm-divisibility-asymmetric-scale-obstruction.md), applied to these narrower, structurally equivalent supports.

## Distinct rows fail at the first possible scale

A distinct lift uses 39s rows, so s≤8. The only remaining candidate is s=7. Every order-21 aggregate at that scale forces original orbit total **42** on the size-21 orbit represented by `2143576`. A set can contribute at most 21, so there are no distinct lifts. Summing the excess above orbit sizes gives minimum 25 across the eight possible aggregates. This is a lower bound on repeats of a true bank, not a proof of a bank attaining 25.

## Exact replay

Use the reduction through `model` of the [350-row conductor note](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md), with its linked setup. For every accepted aggregate the replay also checks the original 1,225 marked cells using the per-row orbit weights, not just the reduced constraints.

```js
function profiles(t,s){
 const d=21*s, ans=[];
 for(const [h,y,c,m] of model(d))for(let k=0;k<m;k++){
   const f=[h-y,2*y,c+8*k],x=t.k.map(w=>w.reduce((a,b,i)=>{const v=BigInt(i?f[i-1]:d);return sub(a,mulq(b.map(BigInt),[-v,1n]));},[0n,1n]));
   x.push(...f.map(v=>[BigInt(v),1n]));
   if(x.some(([a,b],i)=>b!==1n||(a*BigInt(t.sz[i]))%21n!==0n))continue;
   ans.push({hyc:[h,y,c+8*k], totals:x.map(([a],i)=>Number(a)*t.sz[i]/21)});
 }
 return ans;
}

for(const t of result){
 const L=Array.from({length:22},(_,i)=>profiles(t,i+1));
 const sizes=L.flatMap((a,i)=>a.length?[[i+1,a.length]]:[]);
 if(JSON.stringify(sizes)!=="[[7,8],[13,8],[14,15],[16,1],[20,15],[21,22]]")throw Error("scales");
 for(let i=0;i<L.length;i++)for(const P of L[i]){
  const Q=new Uint16Array(1225);
  for(let j=0;j<t.v.length;j++){
   const id=ix.get([...t.v[j]].join(","));
   const coeff=21*P.totals[j]/t.sz[j];
   if(coeff%1)throw Error("orbit total");
   for(const q of O.get(id))for(const z of cells(perms[q]))Q[z]+=coeff;
  }
  if(Q.some((x,k)=>x!==21*(i+1)*desired[k]))throw Error("original cells");
 }
 const j=t.v.indexOf("2143576");
 if(t.sz[j]!==21||L[6].some(p=>p.totals[j]!==42))throw Error("42");
 const rep=Math.min(...L[6].map(p=>p.totals.reduce((s,w,j)=>s+Math.max(0,w-t.sz[j]),0)));
 if(rep!==25)throw Error("repeats");
}
```
