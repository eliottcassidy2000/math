# Topology of the first sixteen-vertex two-rotation prime core

This follows the [p=9,960,169 paired witnesses](https://github.com/eliottcassidy2000/math/commit/22963670aca622c431ee6384925b962d947c7cbc) and the [analogous fifteen-vertex calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/374b55e9863d9c9ef90a846c544c2201402bfef8). For K(T), fill all transitive subsets of the tournament T.

The lower apex-word flag is **contractible**. The transitive spine contributes a full simplex. The link of the apex is the nerve of intervals of admissible cut positions along the spine: at digit i, bit zero requires a cut at or after i, and bit one requires a cut before i. A zero before a one makes the two interval families overlap. Their union is then a single interval, so the link is contractible by the nerve lemma. The whole flag is the union of the full spine simplex and the cone on this link, and is contractible.

The corresponding upper core is **simply connected**, but its reduced mod-two homology has one generator in each of degrees 3 and 4, and zero in every other degree. In particular its Euler characteristic is 1, the same as the lower flag. The upper face counts in ascending dimension are 16,120,476,1050,1267,784,217,21, and its mod-two boundary ranks in positive dimension are 15,105,371,678,588,196,21. These establish the homology claim by subtraction.

For the fundamental group use the star of vertex zero as spanning tree in the one-skeleton (all arcs fill a one-simplex). In the usual edge presentation, a transitive triangle with two trivial edges kills its third edge. Starting from the star's 15 edges, two simultaneous passes kill 89 and 16 further edges. No edge generator remains. This proves simple connectivity separately from mod-two homology.

## Exact replay

```js
const A=[142,284,568,1136,2145,4163,8199,19326,22141,27771,22775,29039,25311,17855,32895,16383];
const n=A.length,Q=1<<n,ok=new Uint8Array(Q),f=Array.from({length:n+1},()=>[]);
const pop=s=>{let k=0;for(;s;s&=s-1)k++;return k;};
ok[0]=1;
for(let s=1;s<Q;s++)for(let t=s;t;t&=t-1){
 const b=t&-t,i=31-Math.clz32(b);
 if(ok[s^b]&&((s^b)&A[i])===(s^b)){ok[s]=1;f[pop(s)].push(s);break;}
}
const ranks=[];
for(let d=2;d<=8;d++){
 const ix=new Map(f[d-1].map((s,i)=>[s,i])),p=new Map();
 for(const s of f[d]){
  let a=0n;
  for(let t=s;t;t&=t-1)a^=1n<<BigInt(ix.get(s^(t&-t)));
  while(a){const b=a&-a;if(!p.has(b)){p.set(b,a);break;}a^=p.get(b);}
 }
 ranks.push(p.size);
}
const kill=new Set(f[2].filter(s=>s&1)),batches=[];
while(true){
 const add=new Set();
 for(const s of f[3]){
  let z=[];
  for(let t=s;t;t&=t-1){const e=s^(t&-t);if(!kill.has(e))z.push(e);}
  if(z.length===1)add.add(z[0]);
 }
 if(!add.size)break;
 for(const s of add)kill.add(s);
 batches.push(add.size);
}
if(f.slice(1,9).map(x=>x.length).join()!=='16,120,476,1050,1267,784,217,21'||
   ranks.join()!=='15,105,371,678,588,196,21'||batches.join()!=='89,16'||kill.size!==120)
 throw Error('certificate');
```

No integral homology or homotopy-type classification of the upper complex is claimed here.


## Rotation quotient: the fixed edge prevents a seven-sheet cover

This is the direct contrast with [Hardy's free bare-core flags](https://github.com/eliottcassidy2000/math/blob/9b5442a910a6845a85569ccfa3287456c120bdd0/research/hardy_chanpak_two_rotation_flag_seven_sheet_quotients_20261213.md). Here the fixed set of each nonidentity rotation is exactly the edge on the two fixed vertices. Any preserved simplex is a totally ordered tournament, so the rotation would have to fix it pointwise. Conversely the two fixed vertices span an edge, and every point on that edge is fixed. Thus quotienting is not a covering map.

The quotient is **simply connected**. To see this without a group-action theorem, base a quotient edge loop at a fixed vertex. An individual edge has a lift, and one may translate that lift by the rotation so its initial vertex matches the preceding chosen lift. The last lifted edge must end at the base vertex because that vertex's orbit has size one. The resulting upstairs loop contracts, and so does its projection. Every loop can be moved into the quotient one-skeleton.

The quotient also retains the same mod-two homology ranks. There are no simplicial inversions, so quotient cellular chains are coinvariants on the original simplicial chains. Over F₂, coinvariants for C₇ are exact: average over all seven group elements to split off the invariant projection. Each original nonzero homology group is one-dimensional over F₂ and admits only the identity linear action. So passing to this quotient retains precisely the generators in degrees 3 and 4. The branched fixed edge kills the possible cyclic monodromy without killing those higher classes.
