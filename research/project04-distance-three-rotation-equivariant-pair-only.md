# Pair-only rotation invariance at Newton distance three

For odd g≥5 and any nontrivial rotation subgroup of order L dividing g, distinct pair-only banks of distance at least three exist at every address count R divisible by L in

    (3g+L)/2 ≤ R ≤ binom(g,2),

and have native rank 2dR. This complements the [mixed distance-three twist](https://github.com/eliottcassidy2000/math/blob/f0ae49d0a301af93002171274b226aa7cd8ff1b4/research/ramanujan_project04_distance_three_rotation_twisted_matching.md) and the [pair-only theorem for distances at least five](https://github.com/eliottcassidy2000/math/blob/72992a4850503c7fbe86892ae6a8c8a939442d6e/research/project04-rotation-equivariant-edge-cover-and-named-singletons.md). At the minimum, the rank surcharge relative to the mixed bank is Ld. The lower bound uses 2R≥3g and the fact that every pair has a free L-orbit. Additional unused pair orbits give the rest of the inventory range.

## One loop and a parity-controlled lift

Set q=g/L. First let q≥3. Keep the base cycle of offset one. Replace the exposed singleton orbit of the twisted matching by the odd cycle of offset q on {0,q,…,(L−1)q}. Match the remaining residue classes by (1,2),(3,4),…,(q−2,q−1), lifting each as an orbit of chords of offset q+1. There are g+L+(g−L)/2 reports, all distinct. The offset q+1 is even since q is odd.

For a nonempty proper support, the base cycle contributes at least two crossings. If it contributes only two, the two shores are intervals. A crossing on the exposed odd cycle gives the third detection unless the whole exposed orbit is on one shore. Then the other shore is a nonempty interval of at most q−1 vertices. All its vertices have a matched chord, and no such chord fits inside that short interval. Thus there is always a third crossing.

For full support the odd base cycle gives an odd number of monochromatic edges. If it gives at least three, stop. Otherwise it has just one monochromatic edge, the break. The exposed odd cycle contributes at least one further detection. A chord of offset q+1 is monochromatic exactly when the break lies in its complementary odd arc: on the even arc, all edges alternate unless the one break is there. The odd arcs of any one chord orbit cover all cycle edges because their length g−q−1≥q and their starting positions are q apart. As q≥3 at least one chord orbit exists. This gives the third detection without counting the same report twice.

If q=1, use offset one plus offset b=(g−1)/2. Both form Hamilton cycles, so proper supports have at least four crossings. The translates of the triangle (0,b,2b) give g triangles with at most two triangles through any edge. Every full-support signing thus has at least ceil(g/2)≥3 monochromatic detections. This case also attains the rounded report bound 2g.

The exposed-loop repair is not justified by quotient coverage alone at distance three. The even offset is what forces detection of the one-break sign word; a lifted loop also costs two local incidences rather than one. This is an exact finite witness-selection test, not a Frobenius comparison theorem.

## Replay

```js
function bank(g,L){
 const q=g/L, E=[];
 for(let u=0;u<g;u++) E.push([u,(u+1)%g]);
 if(q===1){
   for(let u=0;u<g;u++) E.push([u,(u+(g-1)/2)%g]);
 } else {
   for(let t=0;t<L;t++)E.push([t*q,((t+1)%L)*q]);
   for(let i=1;i<q;i+=2)for(let t=0;t<L;t++)
     E.push([t*q+i,((t+1)%L)*q+i+1]);
 }
 if(E.length!==(3*g+L)/2)throw Error("address count");
 return E;
}
for(const g of [5,7,9,11,13]) for(let L=3;L<=g;L+=2)if(g%L===0){
 const E=bank(g,L), N=3**g;
 let d=E.length;const z=new Int8Array(g);
 for(let w=0;w<(N-1)/2;w++){
   let t=w,c=0;
   for(let j=0;j<g;j++){z[j]=t%3-1;t=(t-t%3)/3;}
   for(const [u,v] of E){c+=+(z[u]+z[v]!==0);if(c>=d)break;}
   if(c<d)d=c;
 }
 if(d<3)throw Error([g,L,d]);
}
```
