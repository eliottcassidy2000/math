# Nine universal parity reads correct one lie on rank-five dyadic Tate targets

In the [rank-one universal parity model](https://github.com/eliottcassidy2000/abstract-structures/blob/69a9e30697f2659c09f88eefc13a13fbaf7d3fb1/abstract-concepts/tate-dyadic-rank-one-universal-parity-bank.md) the target is known when decoding but the same linear masks must work for every rank-one reduction in a linked frame. On K5, this differs both from reading fixed edges and from choosing edges after seeing the target. The exact fixed universal parity counts, as a function of the minimum required output distance, are

| Minimum distance | Example interpretation | Fixed parity bits |
|---:|---|---:|
| 1 | clean | 5 |
| 2 | one erasure | 6 |
| 3 | one lie, or two erasures | **9** |
| 4 | one lie and one erasure | **10** |

Rows 3–4 use a finite exhaustive lower certificate; neither is claimed here for arbitrary rank.

## Reduction and the first lower obstruction

Let V=F₂⁵ and W=∧²V, dimension ten. For each nonzero w, the ambiguity space C_w=w∧V has dimension four. The nonzero differences from all such fibers are exactly the 155 nonzero decomposable bivectors D. A universal linear bank T:W→F₂^m has distance at least δ on every fiber iff wt(Tx)≥δ for all x∈D. Standard coding gives δ=2s+e+1 for s lies and e erasures; the affine displacement from the known fiber representative does not affect distances.

For δ=3, the single-error balls of the 16 words T(C_w) already force m≥7. At m=7, each coordinate mask is an alternating bilinear form on the odd-dimensional V, so has a nonzero radical vector w. On that star one coordinate is identically zero, leaving an impossible length-six code of size 16 and distance three (16·7>64).

At m=8 the same observation has a stronger consequence: **T must have rank eight**. For each coordinate i choose a nonzero radical vector of its form. On that star puncture coordinate i, leaving a binary linear [7,4,3] code. Its parity-check columns are seven distinct nonzero vectors in F₂³, so they sum to zero. Thus the code contains the all-ones word. Restoring coordinate i gives 1+e_i in the image of T. These eight vectors are linearly independent: if their sum with coefficients c_i vanishes then every c_i equals Σ c_i, and eight equal bits have sum zero.

## Exact obstruction at eight

The kernel K would now be a two-plane in W with all three nonzero vectors nondecomposable. In W/K, call a nonzero coset good if it contains no decomposable bivector. The preimages of the eight single-bit errors must be a basis of good cosets, and the sum of any two basis vectors must also be good (a weight-two error). Thus in the graph on good cosets with edges for good sums, an independent set of eight vectors must form a clique.

The following finite certificate enumerates all kernel two-planes up to GL(V). Four adjacent swaps and one transvection generate GL(5,2): conjugating the transvection by permutations yields every elementary addition. The replay enumerates each plane by its sorted three nonzero elements, closes its orbit under those generators, then tests its quotient. A branch only adds a good coset adjacent to every earlier choice and outside their linear span; the number of remaining vertices is a safe upper bound. Both the quotient addition and membership of the running span are computed by canonical representatives.

| Representative kernel basis (edge masks) | Orbit size | Good nonzero cosets | Largest linearly independent clique |
|---|---:|---:|---:|
| (20,38) | 1,736 | 120 | 4 |
| (20,40) | 104,160 | 128 | 5 |

No kernel admits the requisite basis. This rules out all eight-mask banks, not just those built from one finite-field compression.

## Achievability and other distance levels

The clean five-bit map from the atlas can be composed with a binary [9,5,3] linear code: take a parity-check matrix with columns the four-bit encodings of 1,...,9. It has rank four and nonzero distinct columns. The replay also verifies nine explicit direct masks on the ten ordered edges. Appending one parity bit makes every weight even, thus raises distance from at least three to at least four. Conversely puncturing one coordinate of a distance-four bank must leave distance at least three, so ten is optimal. The same append/puncture argument at clean distance proves six for distance two, using the clean five-bit lower bound.

This is a universal fixed **parity** bank on rank-one reduced targets, not a claim about target-dependent adaptive edge queries, arbitrary-rank reductions, or unlinked Tate towers.

```js
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const D=[...new Set(Array.from({length:32},(_,x)=>Array.from({length:32},(_,y)=>E.reduce((v,[i,j],k)=>v|((((x>>i)&(y>>j))^((x>>j)&(y>>i)))%2<<k),0))).flat().filter(Boolean))];
const forbidden=new Set(D);
function wedge(x,y){return E.reduce((v,[i,j],k)=>v|((((x>>i)&(y>>j))^((x>>j)&(y>>i)))%2<<k),0);}
function lift(M){
 const cols=E.map(([i,j])=>wedge(M[i],M[j]));
 return Array.from({length:1024},(_,x)=>cols.reduce((s,v,i)=>s^((x>>i&1)?v:0),0));
}
const gsw=Array.from({length:4},(_,i)=>lift(Array.from({length:5},(_,j)=>1<<(j===i?i+1:j===i+1?i:j))));
gsw.push(lift([3,2,4,8,16]));
const key=(a,b)=>{const z=a^b,min=Math.min(a,b,z),max=Math.max(a,b,z);return (min<<10)+(a+b+z-min-max);};
const seen=new Set();
function orbit(a,b){
 const Q=[key(a,b)];seen.add(Q[0]);
 for(let i=0;i<Q.length;i++){
  const a=Q[i]>>10,b=Q[i]&1023;
  for(const M of gsw){const t=key(M[a],M[b]);if(!seen.has(t)){seen.add(t);Q.push(t);}}
 }
 return Q.length;
}
function clique(a,b){
 const p=a^b;const red=x=>Math.min(x,x^a,x^b,x^p);
 const G=new Set(Array.from({length:1024},(_,x)=>red(x)));
 for(const x of D)G.delete(red(x));G.delete(0);
 const ar=[...G],N=new Map(ar.map((x,i)=>[x,i]));
 const adj=ar.map(a=>ar.reduce((mask,b,j)=>G.has(red(a^b))?mask|1n<<BigInt(j):mask,0n));
 const pop=x=>{let n=0;while(x){++n;x&=x-1n;}return n};
 const id=new Map(ar.map((_,i)=>[1n<<BigInt(i),i]));
 let calls=0,best=0,winner=null;
 function go(mask,vs,S){
  calls++;
  if(vs.length>best){best=vs.length;winner=vs;}
  while(mask&&vs.length+pop(mask)>best&&best<8){
   const l=mask&-mask;mask^=l;const i=id.get(l),a=ar[i];
   if(S.has(a))continue;
   go(mask&adj[i],[...vs,a],new Set([...S,...[...S].map(b=>red(a^b))]));
  }
 }
 go((1n<<BigInt(ar.length))-1n,[],new Set([0]));
 return {allowed:ar.length,best,calls,winner};
}
const reps=[];
for(let a=1;a<1024;a++)if(!forbidden.has(a))for(let b=a+1;b<1024;b++){
 const p=a^b;if(p<=b||forbidden.has(b)||forbidden.has(p)||seen.has((a<<10)+b))continue;
 reps.push({a,b,size:orbit(a,b),...clique(a,b)});
}
if(D.length!==155 || seen.size!==105896 ||
 reps.map(r=>r.size+":"+r.best).join()!=="1736:4,104160:5")throw Error("census");
const masks=[784,190,838,417,52,723,922,287,451];
const wt=x=>x.toString(2).replace(/0/g,"").length;
const minDistance=Math.min(...D.map(x=>masks.reduce((s,a)=>s+(wt(a&x)%2),0)));
if(minDistance!==3)throw Error("upper bank");
console.log({reps,total:seen.size,minDistance});

```
