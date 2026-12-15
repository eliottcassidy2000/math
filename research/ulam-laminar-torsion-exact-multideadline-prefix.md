# Exact mixed-precision deadlines for nested torsion marks

This extends the [finite-field service theorem](https://github.com/eliottcassidy2000/math/blob/feba1e227559d66f24e85cf3d9a6dc405cb43bb4/research/ulam-common-prefix-exact-service-trajectories.md) in a setting where individual marks can have different p-adic lengths, without replacing them by field digits. It sharpens the [finite-abelian subgroup polygon](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e617e343652bb42ff84c18fdaf3e60fdefc4f2a8/notes/ulam-common-prefix-finite-abelian-torsion-polygon.md) when the same bank must meet every individual quota at every deadline. This is a statement on a supplied finite affine witness fiber.

Let G be a finite abelian p-group and let H_i≤Ĝ be the image of the dual of mark f_i. Assume these subgroups form a laminar forest: any two are nested or disjoint except for zero, **and the children of every node form an internal direct sum**. Impose the same direct-sum condition for the maximal marks. Repeated identical marks can be collapsed by taking the greatest quota. Sample n independent uniform witnesses. At deadline h, let a_hi be the requested mutual information for mark i in base-p units, an integer from zero to n log_p|H_i|. Use running maxima so the quotas are nondecreasing with h. There is one common nested quotient bank meeting every quota at integer budgets b_h iff
```
b_h ≥ max_{I an antichain} Σ_(i∈I) a_hi       for every h.
```
Even nonlinear or randomized reports cannot beat these requirements. No free or split hypothesis on the inclusion of a child into its parent is required.

## Necessity and construction

All mark outputs in an antichain are jointly independent on G^n. Indeed their dual subgroups have internal direct sum, by induction up the hierarchy, and a nontrivial linear relation of characters would be exactly an obstruction to surjectivity onto the product of mark images. The sum of each selected mark's mutual information is at most the report entropy, as for the field case.

Write ρ_hi=max(a_hi,Σ_child ρ_hj). This is the maximum weight of an antichain in subtree i, and ≤n log_p|H_i|. In the dual Ĝ^n construct subgroups K_hi≤H_i^n of order p^ρ_hi, nested across deadlines and containing all K_hj at the children. Construct from leaves to roots. At each node work **backward** across deadlines. At the terminal time extend the child sum to the required order inside H_i^n. At an earlier time the already chosen K_(h+1),i contains the earlier child sum, by nesting of their chains. Extend that sum to order p^ρ_hi inside K_(h+1),i, possible because every finite abelian p-group has subgroup chains with all intermediate p-power sizes, also in each quotient by a subgroup. The order of the child sum is exactly the sum of the child log orders. This constructs all nodes. Finally sum the maximal-node subgroups; the cost at every deadline equals the largest antichain sum. Reveal the quotient of G^n dual to that sum. The report for any earlier sum is a function of the report for any later sum, and its overlap with H_i^n contains the required K_hi. Each stage can be encoded as further uniform p-ary coset digits inside the previous coset, with no extra entropy or fixed-symbol overhead. Real quotas round down as before.

The backward pass matters: it lets an early parent read spend spare capacity on a direction it can reuse when a future child quota rises. A greedy early enlargement can spend that direction elsewhere. The proof itself never picks a complement of a torsion subgroup inside its parent.

## Tournament instance and boundary

Pick any forest of tournament edges and read potential differences X_i−X_j with vertex potentials uniform mod p^a. The forest's edge differences are jointly uniform; choose a root per component, then edge differences plus root potentials are independent coordinates via the integral tree inverse. For each edge, its readings modulo p,p²,… form a *chain* of dual subgroups, and different forest edges form a direct sum. A complete bank of mixed-depth quotas has exact cost equal to the sum, over the forest edges, of the largest quota requested at any depth on that edge at that deadline. The construction gives one nested bank realizing all of them. On a directed triangle the three unit-length difference marks have a dependency; the three-leaf direct-sum premise fails, and all three marks can be read in two digits rather than their antichain sum three. Thus this prices the forest part of an incidence comparison, not a general cycle relation or a general nonlinear encoding of a tournament.

On a supplied divided Witt fiber apply the condition to the actual higher-precision dual subgroups, not to an unrelated collection of their reductions modulo p. This may fail when marked reads cross or when seemingly disjoint groups have a higher-order relation. It does not find the common source frame or assume source witnesses are uniform.

Replay: enumerate all 15 subgroups of (Z/4)^2 and compare exact nested-quotient feasibility with the antichain criterion at 18,000 deadlines across three hierarchies including nonsplit inclusions.
```js
const size=(b)=>{let n=0;while(b){b&=b-1;n++;}return n;}, rank=b=>Math.log2(size(b));
const plus=(a,b)=>((a+b)&3)|((((a>>2)+(b>>2))&3)<<2);
const sub=(a,b)=>(a&b)===a;
const G=[];
for(let x=1;x<1<<16;x+=2){
 let k=size(x);if((k&(k-1))!==0)continue;
 let v=Array.from({length:16},(_,i)=>i).filter(i=>x>>i&1);
 if(v.every(a=>v.every(b=>x>>plus(a,b)&1)))G.push(x);
}
const mask=L=>L.reduce((s,x)=>s|(1<<x),0);
const configurations=[
 [[65535,mask([0,2]),mask([0,8])],[[1,2],[],[]]],
 [[65535,mask([0,1,2,3]),mask([0,8]),mask([0,2])],[[1,2],[3],[],[]]],
 [[65535,mask([0,2,8,10]),mask([0,2]),mask([0,8])],[[1],[2,3],[],[]]]
];
let seed=612,tries=0;const draw=m=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0,Math.floor(seed/2**32*m));
for(let [H,c] of configurations)for(let z=0;z<1000;z++){
 let a=H.map(()=>0), good=[1], ok=true;
 const req=i=>Math.max(a[i],c[i].reduce((x,j)=>x+req(j),0));
 for(let d=0;d<6;d++){
  a=a.map((v,i)=>Math.min(rank(H[i]),v+draw(2)));
  const b=Math.min(4,req(0)+(z%3===0&&d===5?-1:0));
  if(b<0)continue;
  ok=ok&&b>=req(0);
  good=G.filter(k=>rank(k)<=b&&H.every((h,i)=>rank(h&k)>=a[i])&&good.some(l=>sub(l,k)));
  if(!!good.length!==ok)throw Error([a,b,good,ok]);
  tries++;
 }
}
console.log([G.length,tries]);
```
