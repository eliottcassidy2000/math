# Simultaneous Ferrers repairs: nested fibers and a sharp seeded two/three boundary

In the [marked Ferrers coefficient model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3f12f5cb0576a26f2d3e7b8299341a865900bcef/notes/project11-ferrers-frobenius-fibres-20261215.md), freezing axes partitions the full slot set D by the other coordinates. A restriction creates a false prime-field direction exactly when it takes **one** member of a formerly nonsingleton fiber. Given a mandatory seed S⊆D and nonnegative restoration prices, seek the cheapest superset leaving no false singleton under any chosen freeze. This treats arbitrary overlap more precisely than the [general Hitting Set barrier](https://github.com/eliottcassidy2000/math/commit/fa1b3221f94fd9bc7729140f8fb5760c036d4251).

## One laminar family: any seed, exact optimization

If all nonsingleton fibers form a laminar family (every two are nested or disjoint), add the singleton leaves and the full-root set and use the containment tree, deduplicating nodes. In particular this applies to freeze masks nested by inclusion, since the fibers then form nested partitions. At each node retain three minimum-cost states for selected leaf count 0, 1, or ≥2.

A mandatory leaf has state 1 at price zero and cannot take state 0; an optional leaf takes state 0 or state 1 at its restoration price. Combine children by min-plus truncated addition of their counts at 2. At every constrained fiber discard count 1; at an artificial root keep all its states unless it is also a constrained fiber. These operations are exact because disjoint children share no leaves and their capped counts suffice for all the ancestor constraints. Backtracking gives an optimal repair. There are a constant number of transitions per tree edge, hence linear work once the containment tree is supplied. This does not require every initial fiber to be hit.

## Two seeded laminar families: weighted flow

Call a family *fully seeded* if every constrained fiber already meets S; it may have just one mandatory slot, or more. Such a fiber can never have final count zero. A fiber seeded once therefore needs one new selected slot; a fiber seeded at least twice is automatically safe. Inside each laminar family retain only the inclusion-minimal once-seeded requirements: satisfying them covers all larger once-seeded fibers. The retained requirements within either family are disjoint.

With two families, each optional slot then touches at most one required vertex per shore. Form the bipartite graph of these requirements, with one edge per optional slot at its price and free dummy ports when the slot touches only one shore. A feasible repair is exactly an edge selection giving each required vertex degree at least one. This weighted partial edge cover is an integral minimum-cost circulation: orient the optional capacity-one edges left to right, give source-to-left and right-to-sink arcs lower bound one at the requirements and zero at the dummy vertices, and close the circulation from sink to source. There is no application to an unseeded crossing family here, where adding an edge can itself activate a new forbidden singleton.

In particular two arbitrary freeze **masks** with all their nonsingleton fibers seeded are tractable: each mask by itself is a partition. The proof is distinct from [two-laminar phase-register optimization](https://github.com/eliottcassidy2000/abstract-structures/commit/b908c8b3fe54c36f5ae949074e631d93b40b1c64), which uses a matroid constraint on a different carrier.

## Three seeded masks: NP-complete even on a full binary downset

Reduce [balanced three-dimensional matching](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf#page=15), with three parts X,Y,Z of size n≥2. Make three groups of binary axes. Within each group use its full one-layer downset {0} plus one unit vector for each element of its part. Let D be the product of the three one-layer downsets. This is a binary downward-closed board of polynomial size (n+1)^3. Freeze two groups at a time, in the three possible ways, so each of the three partitions reads just a single group address.

Make the slots (x,0,0), (0,y,0), and (0,0,z) mandatory for all nonzero group addresses. In each partition a real-element fiber is seeded exactly once and the dummy-zero fiber is seeded 2n times. Price a slot (x,y,z) from the matching instance at 1; price every other optional slot at n+1. Under budget n, every restored slot therefore belongs to the matching instance. Exactly 3n real demands must be covered and each restoration covers precisely three. The budget is feasible iff n slots meet every real fiber, which is exactly a perfect three-dimensional matching. Verification is polynomial by checking fiber counts. Equivalently, give every allowed optional slot unit price and forbid the fillers.

Assign pairwise distinct prime extension degrees to the individual binary axes, so the three freeze masks really are subfields in the Ferrers construction. This is complexity in the marked-support and mask encoding, not a statement about fully materialized field tables. It sharpens the number of masks needed for hardness under full seeding to **three**, and does not separate any levels of PH or supply a Project 11 pivot.

The [Ferrers translation](https://github.com/eliottcassidy2000/translations/commit/3b8a51425e8ea0446283d9693ab4cada64bd9a7d) identifies the false-slot carrier exactly; the [fixed-erasure copy bank](https://github.com/eliottcassidy2000/math/commit/00a25f1e7d552291442135cf96d76da49a81927e) purchases exponent reads instead of named coefficient slots. Keeping the two types of acquisition separate is essential.

Replay: 1,200 weighted nested-mask boards compared with exhaustive repair, and all 256 smallest balanced three-part matching instances checked against the seed-demand construction.

```js
let seed=1033;const rng=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>8)%n;};
const pc=n=>{let s=0;while(n){n&=n-1;s++;}return s;};let replay=0;
for(let t=0;t<1200;t++){
 const D=Array.from({length:16},(_,x)=>x).filter(x=>rng(3)!==0).slice(0,12), n=D.length,full=(1<<n)-1;if(!n)continue;
 let mandatory=rng(1<<n), prices=D.map(()=>rng(12)), active=new Set(), freeze=0;
 for(let j=0;j<4;j++){freeze|=1<<rng(4);let z=new Map();D.forEach((x,i)=>{let u=x&~freeze;z.set(u,(z.get(u)??0)|(1<<i));});for(let v of z.values())if(pc(v)>1)active.add(v);}
 const V=[...new Set([full,...active,...D.map((_,i)=>1<<i)])].sort((a,b)=>pc(a)-pc(b)), children=new Map(V.map(v=>[v,[]]));
 for(let i=0;i<V.length;i++){let v=V[i],p=V.slice(i+1).find(z=>(v&z)===v);if(p)children.get(p).push(v);}
 function calc(v){if(pc(v)===1){let j=Math.log2(v);return [mandatory&v?Infinity:0,mandatory&v?0:prices[j],Infinity];}let a=[0,Infinity,Infinity];for(let w of children.get(v)){let b=calc(w),z=Array(3).fill(Infinity);for(let i=0;i<3;i++)for(let j=0;j<3;j++)z[Math.min(2,i+j)]=Math.min(z[Math.min(2,i+j)],a[i]+b[j]);a=z;}if(active.has(v))a[1]=Infinity;return a;}
 let best=Infinity;for(let S=0;S<=full;S++)if((S&mandatory)===mandatory&&[...active].every(v=>pc(S&v)!==1)){let c=0;for(let i=0;i<n;i++)if((S&~mandatory)>>i&1)c+=prices[i];best=Math.min(best,c);}
 if(best!==Math.min(...calc(full)))throw Error("laminar");replay++;
}
let box=0;const T=Array.from({length:8},(_,i)=>[i&1,(i>>1)&1,i>>2].map(j=>j+1)), seeds=[[1,0,0],[2,0,0],[0,1,0],[0,2,0],[0,0,1],[0,0,2]];
for(let A=0;A<256;A++){
 let m1=false,m2=false;
 for(let i=0;i<8;i++)if(A>>i&1)for(let j=i+1;j<8;j++)if(A>>j&1){
   if((i^j)===7)m1=true;
   let all=seeds.concat([T[i],T[j]]);
   if([0,1,2].every(k=>[0,1,2].every(v=>all.filter(b=>b[k]===v).length!==1)))m2=true;
 }if(m1!==m2)throw Error("3DM");box++;
}
console.log({replay,box});
```
