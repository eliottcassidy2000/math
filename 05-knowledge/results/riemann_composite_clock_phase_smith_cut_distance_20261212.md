# A Smith ledger and exact error distance for composite phase comparisons

December 12, 2026. In the marked phase model behind [Kaczynski's composite comparisons](https://github.com/eliottcassidy2000/math/commit/f160050eb2c21bdbd08e3f1e67316c458588bd10) and the [later all-length quartic reconstruction](https://github.com/eliottcassidy2000/math/commit/ff3b262818e628eb49c21cce286a4aaa18ee7c66), a local phase x_v is known modulo a chart's conductor N_v. A comparison edge reads x_v−x_w modulo gcd(N_v,N_w), or a stated divisor of that gcd. Beyond whether the comparisons glue, three exact questions can be answered: what finite group of phase errors survives, how many bad comparisons can be tolerated, and when a single tree is enough.

## The hidden group is a precision forest

Fix a prime p, with vertex depths e_v=v_p(N_v) and comparison precisions k_e. For this prime, write G_j for the graph of vertices with e_v≥j, using only edges with k_e≥j. Process comparison edges from greatest precision down. Whenever two components merge at precision k, keep the representative with greater e (break ties consistently). Link the other representative v to it at precision k. At the end, link all remaining representatives to the globally deepest root using precision zero.

The hidden p-primary phase group, after quotienting by simultaneous global rotation, is exactly
```
product over nonroot representatives v of Z / p^(e_v−k_v).
```
Unit factors may be discarded. Different primes combine by CRT. In particular the factors, not just their product, distinguish one missed deep constraint from several shallow ones.

To prove this, replacing an edge by a link between its current representatives is legitimate: all previous comparison paths inside those components agree at least to its precision. An edge within a component is already implied. With parent precision no shallower in its modulus, the independent difference coordinate at v is x_v−x_parent modulo p^e_v, constrained exactly to the subgroup of multiples of p^k_v. Pick the root freely, then recover the vertex phases along the oriented forest, in which every nonroot vertex has exactly one parent. Quotienting by the global phase kills just the root variable, which proves the formula. The factors have total p-log order Σ_j (number of components of G_j−1), summed through the greatest nonempty depth.

Example with three depth-two vertices: one full link and one missing link leave a single order-p² ambiguity. Two precision-one links leave two independent order-p ambiguities, with exactly the same number of survivors. In the triangle 30,42,70, omit edge 30–70 and the surviving ambiguity is precisely order five; taking all three edges removes it.

## Bad comparisons cost exactly the weakest prime-power cut

For a nontrivial comparison code, its minimum Hamming distance modulo global rotation is
```
min over p,j with at least two vertices of the edge connectivity of G_j.
```
A disconnected layer has connectivity zero, meaning a genuine phase discrepancy can be completely invisible. Parallel edges count separately, so this also handles repeat reads. With positive distance d, e arbitrary erroneous comparisons and r arbitrary omitted ones are jointly correctable exactly when 2e+r<d, in this abstract model. The same cut proof works with a nonnegative weight on each discrepancy.

Indeed, any nonglobal assignment differs modulo some p^j on the vertices at that depth. Partition those vertices by their residue. All edges across a cut separating one residue class from the others give nonzero readouts. In the other direction, choose a minimum layer cut and add the phase p^(j−1), at prime p only, on one side of it. Every comparison of smaller precision is blind to the change, and every comparison in that layer across the cut detects it. It changes no other prime component. This is exact equality, not just an upper bound from the forest. The standard minimum-distance criterion follows by comparing two possible corrupted transcripts; failure at 2e+r≥d is obtained by erasing r locations and dividing the remaining differing coordinates between the two transcripts. For 30,42,70 every one of the three odd prime overlaps is supported by just one pair: one arbitrary bad comparison requires three copies of each of the three pairs.

## Two prime towers always have a comparison tree

Suppose only two towers require checks. Any common already-anchored dyadic phase may be omitted; if all charts have a common unanchored dyadic depth, the tree itself handles that as well. Plot each chart at (e_p,e_q). Take the coordinatewise maximal points, choosing a representative of any coincident points, and link them in increasing first-coordinate order. Along this path the second coordinate decreases. Attach every other vertex to any maximal point that dominates it in both coordinates. Each p-layer meets a suffix of the path and has its leaves attached inside the layer; each q-layer meets a prefix. This gives a single n−1 edge comparison tree satisfying both towers simultaneously. If the common dyadic phase is unanchored, n−1 is also necessary by ordinary connectivity. Three towers can already require a cycle, as 30,42,70 show.

If comparison costs differ and only the two towers remain, the exact weighted optimum is a [weighted matroid intersection](https://doi.org/10.1016/0196-6774%2881%2990032-8) on omitted edges. For a prime p, sort possible edges by the smaller endpoint depth. At each level, contract all vertices of strictly greater depth to a single point if nonempty; use the graphic matroid on that level's edges, loops allowed. Take the direct sum over levels, with edges of depth zero assigned as loops. A retained set spans this matroid exactly when each prime layer is connected, by induction descending the levels. Omitted edges are therefore independent in the dual. Maximize omitted cost in the intersection of the two duals. This statement assumes full overlap precision for edges and that dyadic gluing, if needed separately, is already secured.

## Signed triples as a marked triangle check

Orient the triangle (30,42,70) cyclically. Its odd overlaps are respectively 3,7,5, all on different edges. In an **inhomogeneous** test with prescribed edge differences, any labels pass the odd-part consistency check: each odd prime sees only its single edge. The shared dyadic layer sees the entire triangle, and demands that the circulation vanish modulo two. Thus (2,−5,3) with sum zero lifts at all four prime components, while (−1,5,−7) with sum −3 fails exactly the dyadic comparison. This is a literal relation between marked transition data, not an assertion that either triple arises from an actual binary clock or a marked Frobenius chart. The finite phase forest does not provide cross-prime Hodge/Frobenius descent or an absolute shtuka.

## Archive draws

- [Unit-phase Bézout gluing](https://github.com/eliottcassidy2000/math/commit/e2843226f04312b0951c21a49c44147fffb79e9a): separate integral lift data from what a low-precision chart can see.
- [Capacitated gluing deadlines](https://github.com/eliottcassidy2000/math/commit/fd44b213351596af26bbb514bc2becdc73ca96a0): the weakest cut determines the adversarial readout, not the mean number of comparisons.
- [Two-port tournament gluing and divisor arrangements](https://github.com/eliottcassidy2000/math/commit/7d5c27c1f53ef90f2da1efad4793b90f53a75cd5): the observer ports and labels must be retained before comparing local signatures.

## Replay

Includes 78,923 literal anchored residue assignments, checking killed-by-p^h counts and the minimum distance, plus 2,048 independent two-tower trees.

```js
function elder(e,E){
 const n=e.length, R=e.map((_,i)=>i), d=e.slice();
 const root=i=>R[i]===i?i:(R[i]=root(R[i]));
 const es=E.slice().sort((a,b)=>b[2]-a[2]);
 for(const [v,w,k] of es){let i=root(v),j=root(w);if(i===j)continue;
  if(e[i]<e[j]||e[i]===e[j]&&i>j)[i,j]=[j,i];
  R[j]=i;d[j]=e[j]-k;
 }
 const g=e.indexOf(Math.max(...e));d[g]=0;
 return d.filter(x=>x>0).sort((a,b)=>a-b);
}
function mincut(e,E){
 let best=Infinity;
 for(let h=1;h<=Math.max(...e);h++){
  const A=e.map((x,i)=>x>=h?i:-1).filter(i=>i>=0);
  for(let S=1;S<(1<<(A.length-1));S++){
   let v=0;for(let i=0;i<A.length;i++)if((S>>i)&1)v|=1<<A[i];
   best=Math.min(best,E.filter(([i,j,k])=>k>=h&&((v>>i)^(v>>j))&1).length);
  }
 }return best;
}
function tree(a,b){
 const n=a.length, I=a.map((_,i)=>i);
 const F=I.filter(i=>!I.some(j=>j!==i&&a[j]>=a[i]&&b[j]>=b[i]&&
                                         (a[j]>a[i]||b[j]>b[i]||j<i)));
 F.sort((i,j)=>a[i]-a[j]);
 const T=F.slice(1).map((i,j)=>[i,F[j]]);
 for(const i of I)if(!F.includes(i))T.push([i,F.find(j=>a[j]>=a[i]&&b[j]>=b[i])]);
 return T;
}
let r=1357911;const rand=k=>((r=(1664525*r+1013904223)>>>0)>>>10)%k;
let groups=0,assignments=0,plans=0;
for(const p of [2,3])for(let z=0;z<512;z++){
 const n=2+rand(3),e=Array.from({length:n},()=>rand(4)),m=e.map(i=>p**i);
 const all=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)all.push([i,j,Math.min(e[i],e[j])]);
 const chosen=all.map(([i,j,k])=>[i,j,rand(k+1)]);
 const root=e.indexOf(Math.max(...e)),d=elder(e,chosen),c=[0,0,0,0],s=[];
 let best=Infinity, testBest=Infinity;
 function go(i){
  if(i===n){
   assignments++;
   const v=all.filter(([a,b,k])=>(s[a]-s[b])%p**k!==0).length;
   if(s.some(x=>x!==0)){best=Math.min(best,v);testBest=Math.min(testBest,chosen.filter(([a,b,k])=>(s[a]-s[b])%p**k!==0).length);}
   if(chosen.every(([a,b,k])=>(s[a]-s[b])%p**k===0))
    for(let h=0;h<=3;h++)if(s.every((x,i)=>(p**h*x)%m[i]===0))c[h]++;
   return;
  }
  for(let j=0;j<(i===root?1:m[i]);j++){s[i]=j;go(i+1);}
 }go(0);
 for(let h=0;h<=3;h++)if(c[h]!==p**d.reduce((t,z)=>t+Math.min(h,z),0))throw Error("group");
 if(best!==mincut(e,all)||testBest!==mincut(e,chosen))throw Error("distance");
 groups++;
}
for(let z=0;z<2048;z++){
 const n=2+rand(13),a=Array.from({length:n},()=>rand(8)),b=Array.from({length:n},()=>rand(8)),T=tree(a,b);
 if(T.length!==n-1)throw Error("rank");
 for(const e of [a,b])for(let h=0;h<=Math.max(...e);h++){
  const I=e.filter(x=>x>=h).length;
  if(T.filter(([i,j])=>e[i]>=h&&e[j]>=h).length!==I-1)throw Error("tower");
 }plans++;
}
console.log({groups,assignments,plans});
```
