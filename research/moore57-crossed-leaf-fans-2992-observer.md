# Crossed leaf fans give a 2,992-read conditional Moore observer

The [Hoffman–Singleton address](https://github.com/eliottcassidy2000/math/blob/aef901eaef008939fedd5eb68f40d1cbc32f3429/research/hoffman-singleton-optimal-banks-root-pair-matching-address.md) chooses a root and an omitted edge between two leaf groups; three-branch returns happen to be involutions there. In any degree-d diameter-two Moore graph, the same marked edge gives two fans whose **relative permutation**, not the individual returns, controls the entire feedback problem. This yields 2,992 fixed observations in degree 57 if the graph exists. It is an upper bound for observing hidden colors, not the imposed-pin budget.

## The induced construction

Fix a root r. Its d neighbors are hubs, with d−1 leaves per hub. Different leaf groups are joined by perfect matchings, and there are no within-group edges. Omit two hubs b,c and choose a matched edge uv, u in b's group B and v in c's group C. Omit u and v. Keep the root, the other d−2 hubs, and all d−2 other matched pairs between B and C.

For each other hub i write a_i for the unique leaf in its group adjacent to u and z_i for the unique leaf adjacent to v. These are distinct (otherwise the omitted edge sits in a triangle). The a_i are independent because they share u; the z_i are independent because they share v. An a_i--z_j edge would give the square u--a_i--z_j--v--u, so there are no edges between the two fans.

Each a_i has one additional neighbor in C, not v. These C-neighbors are distinct: equality for two i gives a square through u. Hence they biject to the d−2 retained sites in C. Symmetrically the B-neighbors of z_i biject to the retained sites in B. All other edges in the construction are now specified: the fans attach to their own hubs; the only other edges are root-to-hub edges and the B--C matching. In particular, for each retained matched pair there is one five-edge link
```
hub i -- z_i -- leaf in B -- leaf in C -- a_j -- hub j.
```
The links define a permutation `i -> j` on the d−2 retained hubs, with disjoint link interiors. A fixed point is a pentagon at one hub.

## Exact cycle list

Without the root the links form cycles of length 5ℓ, one per permutation cycle of length ℓ. With the root, an induced cycle can traverse only one link between distinct hubs: any cycle through at least two successive links has an intermediate hub adjacent to the root, hence a chord. Those one-link cycles through the root have length seven. A fixed point still has its pentagon. Thus the only forbidden induced cycles are the 5ℓ cycles with 3 dividing ℓ.

For each such permutation cycle, remove one z leaf belonging to one of its links. This hits every forbidden support. Deleting vertices cannot create an induced cycle on any already present vertex set. Exactly one deletion per forbidden permutation cycle is necessary if all other vertices of the chart are to be kept, since those cycles are disjoint.

Consequently the graph has a safe remainder of size at least
```
1 + 5(d−2) − floor((d−2)/3).
```
At d=57 this keeps at least 258 vertices and gives a fixed bank of at most **2,992** reads, improving the [four-branch 3,039 bank](https://github.com/eliottcassidy2000/math/blob/5b43d156260caeea133c3ee7a4d8cb44f0417726/research/moore57-four-branch-3039-observer.md). A 52–56 imposed-pin bound is a different question.

## Hoffman–Singleton replay and archive connection

In degree seven the verified two-sheet returns are transpositions on each two-element orbit; the relative permutation of the fans is the identity. The exact address replay below confirms 6,300 pentagon stars and the 1/50/75 profile per hub on its own shore (1/16/11 sites respectively). The [26-site census](https://github.com/eliottcassidy2000/math/blob/9c49a3a62d623f23ff90b53eaa8dc92e6fec9aef/research/hoffman-singleton-optimal-observation-6300-pentagon-stars.md) independently supplies global completeness; the new degree-57 bound uses no computational assumptions about that graph.

The old [fixed-port, variable-fringe return dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md) says to keep actual named transport rather than its dimension. Here the two physical matching maps produce a relative permutation; stretching each link by five preserves divisibility by three, while the common root turns longer root cycles into chorded ones.

```js
console.log((()=>{
const n=50,A=Array.from({length:n},()=>new Set);
const add=(u,v)=>{A[u].add(v);A[v].add(u);};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const hit=(u,S)=>{const m=S.filter(v=>A[u].has(v));if(m.length!==1)throw [u,S,m];return m[0];};
const full=new Set, total={}, local=new Set;let perms=0;
for(let r=0;r<n;r++){const H=[...A[r]],L=new Map(H.map(h=>[h,[...A[h]].filter(v=>v!==r)]));let hist={};
for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++){
 const b=H[i],c=H[j],B=L.get(b),C=L.get(c),I=H.filter(h=>h!==b&&h!==c), BC=B.map(x=>hit(x,C));
 for(const h of I){const X=L.get(h),g=BC.map(y=>B.indexOf(hit(hit(y,X),B)));if(g.some((x,i)=>x<0||x===i||g[x]!==i))throw [r,b,c,h,g];perms++;}
 for(let t=0;t<B.length;t++){
  const u=B[t],v=BC[t],K=new Set([r,...I,...B.filter(x=>x!==u),...C.filter(x=>x!==v)]);
  const arms=[];
  for(const h of I){const X=L.get(h),a=hit(u,X),d=hit(v,X),qx=hit(a,C),px=hit(d,B);
   if(!A[px].has(qx)||px===u||qx===v)throw [r,b,c,t,h];
   arms.push([h,a,qx,px,d]);K.add(a);K.add(d);
  }
  if(K.size!==26)throw K;
  const edges=new Set(), key=(a,b)=>a<b?a*50+b:b*50+a;
  for(const arm of arms){edges.add(key(r,arm[0]));arm.forEach((a,k)=>edges.add(key(a,arm[(k+1)%5])));}
  const ks=[...K].sort((x,y)=>x-y);for(const x of ks)for(const y of ks)if(x<y&&A[x].has(y)!==edges.has(key(x,y)))throw [x,y,ks];
  const k=ks.join(",");if(full.has(k))throw "duplicate";full.add(k);
  const l=ks.filter(x=>(x<25)===(r<25)).length;hist[l]=(hist[l]??0)+1;
  const g=Math.min(l,26-l);total[g]=(total[g]??0)+1;
 }
}local.add(JSON.stringify(hist));}
return {banks:full.size,perms,rootSide:[...local].map(JSON.parse),smallerSide:total};
})());
```
