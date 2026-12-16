# Mixed width-eight masks have the same half-leading stem cost

**PROVED with exact finite rational replay.** Let J pure disjoint forbidden pairs be realized by full or alternating optional width-eight blocks over one common stem. Pure means no set is inadmissible unless it contains one of the named pairs; there are no background branches. Then the optimal shared-stem gap count is **(1/2+o(1)) J log J**, just as for [full masks](https://github.com/eliottcassidy2000/math/blob/56c983c8ad730a142e71aa2954e02b63b78e288d/research/ramanujan-gilbreath-full-pair-stem-exact-half-leading-constant.md). This is a statement about synthetic wheels, not consecutive primes. The [saturated-transversal card](https://github.com/eliottcassidy2000/abstract-structures/blob/9137a364df09be391edb677983d75e8412929510/abstract-concepts/gilbreath-two-moments-rule-out-saturated-binary-transversals.md) gives the four-pair counting bound, but does not exclude three mixed pairs at almost all primes.

## Eight words and the rational obstruction

Center at the seam. A full block has slots j·u for j=1,...,8. An alternating block has slots j·u and j·u−C for j=1,...,4, where u is its mark plus the common filler C. The seam itself is excluded; repeated addresses count once. If a prime witnesses three pure disjoint pairs, all eight incidence words that select exactly one endpoint per pair appear: take the opposite transversal, choose a hole it misses, and note that every complete pair fills the wheel. In particular each cross-pair of endpoints (endpoints drawn from two different pairs) has at least two distinct common addresses. No two endpoints can have the same footprint: within a pair their union would not fail, and between pairs a forbidden mixed pair would result.

Over Q the eight words cannot all occur. Here is the exhaustive reduction behind the replay:

1. If C≠0, divide by C. A cross coincidence gives j·u−k·v=h with h=0,1,−1. If some cross-pair admits two independent coefficient rows, they fix its two slopes. Enumerate these anchors by the slot equations and Cramer's rule. For each anchor in groups A and B, both endpoints in group C must share two addresses with both anchors. With that pair fixed, the partners of A and B lie in explicit intersections of three finite neighbor lists; check the last cross-pair and the eight words.
2. If no cross-pair has independent equations, each cross coincidence must have h=0. In fact a cross-pair has at least two *distinct* common addresses, so choose equations for those. Proportional rows with nonzero right-hand side would have proportionality 1 since both right-hand sides are ±1, then the same two indices and the same unique ordered offset pair with that signed offset difference, giving only one address. Thus the proportional equations are homogeneous. A cross coincidence joins slopes by a positive rational ratio; all six slopes are in the same scaling family because the cross-pair graph is connected. If all slopes were zero, footprints would have at most one nonseam address. Normalize one slope to 1. For finding a witness it is enough to use the generic space (slope coefficient, offset): all cross coincidences preserve both. Specializing may cause additional coincidences within one branch or one pair, which can only destroy an already matched cross witness. It cannot create one by merging across different offsets, since that would be a nonhomogeneous cross coincidence. This justifies the second census with two distinct offset bands.
3. If C=0, the alternating footprint is just four dilates. Normalize any slope to 1 and repeat the homogeneous census with a single band. This separate check is necessary: replacing the four-dilate block by an eight-dilate block could destroy a private word.

## From rationals to an asymptotic theorem

A wheel configuration only depends on which of 48 labeled slots and the seam coincide. There are finitely many equality partitions. For each partition, its equalities and inequalities are homogeneous linear conditions over the integers in the six slopes and C. Outside finitely many primes the rank of the equality matrix, and of that matrix with any one inequality row appended, equal their rational ranks (use a nonzero maximal minor for each matrix). If a partition is realized at any such prime, no inequality is identically zero on the rational solution space. Over Q the finitely many forbidden hyperplanes cannot cover that space, so the same partition has a rational realization. This contradicts the census. Thus a wheel can witness three mixed pairs only at finitely many primes; no exact list of those exceptional primes is needed for the leading term.

Assign each forbidden pair to one witnessing prime. A stem of P gaps contributes at most P+1 addresses and two optional blocks contribute at most 16, so all witnessing primes are at most P+17. At exceptional primes, the general binary transversal count gives at most four assigned pairs (2^(d−1)≤8). Hence J≤2π(P+17)+O(1), and the prime number theorem gives the lower half constant. The full-mask straight-run and CRT construction in the pinned source is also an upper construction in the mixed problem. This fixes the same leading constant without assuming the optional masks are known in advance.

## Replay (JavaScript)

The counters are search iterations, not counts of distinct configurations; some configurations could have multiple anchors. Rational numerators and denominators in this bounded search fit exactly in JavaScript integers (each anchor uses an integer 2×2 determinant of magnitude at most 64; at most two neighbor divisions by ≤8 are needed to generate a candidate). Every tested rational residual and coordinate equality uses a reduced pair, never floating point division of nonintegers.

```js
function rational(generic=false,zero=false){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const frac=(n,d)=>{if(d<0){d=-d;n=-n;}const f=gcd(Math.abs(n),d);return [n/f,d/f];};
 const slots=[Array.from({length:8},(_,i)=>[i+1,0]),Array.from({length:4},(_,i)=>[[i+1,0],[i+1,-1]]).flat()];
 if(zero)slots[1]=slots[1].filter(([j,o])=>o===0);
 const V=new Map(),N=new Map(),A=new Map();
 function name(t,n,d){let [u,v]=frac(n,d), k=[t,u,v].join();if(!V.has(k))V.set(k,[t,u,v]);return k;}
 function loc(n,d,o){if(!generic){n+=o*d;o=0;}return [...frac(n,d),o].join();}
 function support(k){if(!A.has(k)){let [t,u,v]=V.get(k); A.set(k,[...new Set(slots[t].map(([j,o])=>loc(j*u,v,o)))].filter(x=>x!=="0,1,0"));}return A.get(k);}
 function neighbors(k){
  if(N.has(k))return N.get(k);
  const H=new Map();
  for(const z of support(k)){let [u,v,o]=z.split(",").map(Number);
   for(let t=0;t<2;t++)for(const [j,b] of slots[t]){if(generic&&b!==o)continue;
    const q=name(t,u-(generic?0:b*v),j*v);if(q===k)continue;
    if(!H.has(q))H.set(q,new Set());H.get(q).add(z);
   }
  }
  const R=new Set([...H].filter(([q,Z])=>Z.size>=2).map(([q])=>q));N.set(k,R);return R;
 }
 function succeed(R){let L=new Map();for(let i=0;i<6;i++)for(const z of support(R[i]))L.set(z,(L.get(z)??0)|1<<i);
  const B=new Set(L.values());for(let i=0;i<8;i++){let v=0;for(let j=0;j<3;j++)v|=1<<(2*j+(i>>j&1));if(!B.has(v))return null;}return [R.map(x=>V.get(x)),[...L]];
 }
 const anchors=new Map();
 function add(a,b){if(a>b)[a,b]=[b,a];anchors.set(a+':'+b,[a,b]);}
 if(generic){for(let t=0;t<2;t++){let a=name(t,1,1);for(const b of neighbors(a))add(a,b);}}
 else for(let t=0;t<2;t++)for(let s=t;s<2;s++){
  const E=slots[t].flatMap(([j,x])=>slots[s].map(([k,y])=>[j,k,y-x]));
  for(let i=0;i<E.length;i++)for(let l=i+1;l<E.length;l++){const [j,k,h]=E[i],[J,K,H]=E[l],D=k*J-j*K;if(D===0)continue;
   let a=name(t,k*H-K*h,D),b=name(s,j*H-J*h,D);if(a!==b&&neighbors(a).has(b))add(a,b);
  }
 }
 let checked=0;
 for(const [a,b] of anchors.values()){
  const na=neighbors(a),nb=neighbors(b),C=[...na].filter(x=>nb.has(x));
  for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
   const c=C[i],d=C[j],nc=neighbors(c),nd=neighbors(d);
   const UA=[...nb].filter(x=>x!==a&&x!==b&&x!==c&&x!==d&&nc.has(x)&&nd.has(x));
   const UB=[...na].filter(x=>x!==a&&x!==b&&x!==c&&x!==d&&nc.has(x)&&nd.has(x));
   for(const aa of UA)for(const bb of UB)if(aa!==bb&&neighbors(aa).has(bb)){
    checked++;const ans=succeed([a,aa,b,bb,c,d]);if(ans)return {ans,checked,anchors:anchors.size};
   }
  }
 }
 return {ans:null,checked,anchors:anchors.size};
}
const out=[rational(false),rational(true),rational(true,true)];
const expected=[{ans:null,checked:297599,anchors:813},{ans:null,checked:2590,anchors:31},{ans:null,checked:707,anchors:23}];
if(JSON.stringify(out)!==JSON.stringify(expected))throw Error(JSON.stringify(out));
```
