# A meet-closed two-spare lane set cannot insure a large certificate

[Fermat's 37-lane universal lower bound](https://github.com/eliottcassidy2000/math/blob/49c7083cbbfe0a097c53aea5acb14fd61ac23645/research/fermat_pascal_optimal_lane_fibers_and_single_erasure_20261214.md) rules out 36 reads for protecting 35 payments against one erasure. [Hadamard now supplies 56](https://github.com/eliottcassidy2000/math/blob/006be071391ceb27421e0d01dfbda5f281df0b54/research/gilbreath_pascal_single_erasure_56_lanes_and_43_extension_barrier_20261214.md) and an extension-only bound. There is also a dimension obstruction on a completely different layout: in a D-bit Boolean Pascal cube, **no meet-closed k-set with k>max(D+1,6) can retain k−2 payments after every single erasure**, regardless of its observed bits. In particular any 37-lane solution on the nine-bit 512-cell panel would have to be non-meet-closed. This does not rule out a non-meet-closed 37-set.

## Convert the insurance into a poset condition

Let Q be the meet-closed family of k queried submasks, ordered by inclusion. A Boolean output under at least one read has a least containing read, so the observed bits are the zeta transform of the disjoint bucket-parity vector u. Put w=wt(u). The exact floor with all reads is w. For a∈Q the erased lane may flip, which changes the bucket vector by one column of inverse zeta μ. With weight measured over F₂, the decrease obtained by this flip is
```
 Δ(a) = # odd entries on supp(μ e_a) − # even entries on supp(μ e_a).
```
The original no-flip completion is also allowed; hence insurance at k−2 means w≥k−2 and Δ(a)≤w−k+2 at every a. The column always contains a and each immediate upper cover. When a has only one upper cover c its column is locally just {a,c}: the Möbius recurrence cancels all later entries. More generally the same applies inside the interval ending at a specified upper endpoint if only one cover lies below that endpoint.

### No even buckets

All column entries count positively; each column may have at most two entries. Two incomparable elements have a meet in Q, and that meet has at least two distinct upper covers. The affected column would have at least three entries. Hence Q is a chain, k≤D+1.

### One even bucket e

Every nonmaximal odd element must be below e. Otherwise its column contains its odd diagonal and at least one odd cover, already too large for the allowed decrease of 1. Odd elements below e form a chain: if x,y are incomparable below e, their meet z is odd and has two odd covers along the two branches (neither cover can be e). If e occurs in its inverse column, it cancels at most one of the three positive entries, still leaving decrease ≥2. The odd elements outside the ideal of e are all maximal. Any two of them meet below e, since the meet is nonmaximal. Thus their nonempty sets of bits outside e are pairwise disjoint. There are at most |e| odd elements strictly below e, and at most D−|e| outside, giving k≤D+1 after adding e itself.

### Two even buckets e₁,e₂

The allowed decrease is now zero. Every odd element has an even element above it. It cannot have two odd covers, which would give three positive entries against at most two negatives. If it has an odd cover, it needs an even cover as well: otherwise the unique-cover formula gives two positive entries.

If e₁,e₂ are incomparable, no odd element can have an odd cover. Indeed an odd a with odd cover y would need an even cover e₁. The element y must be below the other even e₂ since distinct covers are incomparable. Below e₂ the only cover of a would be y, so μ(e₂,a)=0 and the two positive entries from a,y cannot be offset. Two distinct odd elements cannot be comparable either: the path between them would contain an odd-to-odd cover or place one even below the other. Nor can they be incomparable, because their meet is either odd and comparable to them, or even, again causing two comparable evens above that meet. At most one odd remains in this case.

If e₁<e₂, partition odd elements into A (below e₁) and B (below e₂ but not below e₁). Elements of B each have only one upper cover and it is e₂: with only one eligible even above, the loss bound leaves room for the odd diagonal and that even alone. In particular B is an antichain. A is a chain (the meet of incomparable A elements would have two odd covers). In fact |A|≤1: if two A elements are comparable, the lower one has an odd cover below the upper; neither even, both lying above the upper, can then be a cover. Split B again according as its members lie above e₁ or not. The first set has size b≤2. For b≥1, its members are precisely the covers of e₁, other than the case b=0 in which e₂ covers e₁ directly. There are b positive contributions in the column of e₁ and at most two negative ones; b≥3 is forbidden. There is at most one B element not above e₁. To see this, its meet with any other such B element cannot be e₁, e₂, or a member of B, so it must be the unique member of A. Every B element not above e₁ covers that A element, if it exists; two would give two odd covers. We get k≤2+1+2+1=6.

For D≥4 the maximum max(D+1,6) is attainable across the two options: an all-odd length D+1 chain loses at most two payments, and the four-bit board Q={0,1,3,5,8,15}, with even fibers 1 and 15 and the other four odd, retains four payments through every one-lane erasure. Unread padding coordinates do not change these floors. This is an information theorem for unrestricted completions, not prime reconstruction.

## Replay and reference points

The finite replay exhausts 6,561 three-bit row/transcript pairs. For comparison it also implements the one-short exact test, obtained independently by [Neményi](https://github.com/eliottcassidy2000/math/blob/61d10ade13414b0adde224e48f3d5c71efb5bed3/research/gilbreath_pascal_raw_lane_near_saturation_matching_and_three_column_boundary_20261214.md): in restricted column-basis coordinates, an all-ones target permits singletons and pair columns only, with no disjoint pair edges when the permitted saving is one. With one zero target coordinate, nonsingletons must include it; the other part has one or two coordinates. The two-active edges must intersect pairwise and each active singleton flag must be in every edge. The short structural proof for the latter: pick a set of distinct nonsingletons in a candidate savings word. On active coordinates draw the selected edges, retaining the singleton flags. A component with v active vertices, m edges and f flags contributes at most v−m−f≤1−f to savings, before paying for the odd inactive coordinate when needed. Positive components are unflagged trees with all active degrees odd and hence odd m. If there is just one positive component, overall savings needs a zero-contributing component of odd cost to cancel its inactive parity. Such a component must contain a flag, disjoint from a selected edge in the first component. Two positive components supply disjoint edges. The forbidden combinations each conversely give a saving by themselves. Active basis-supported fills and the inactive singleton account for all remaining bits.

Archive moves: [Euler's meet-closure equality criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5372290cd58f5d83dee261d682bf473db34e1a1d/cards/marked-ray-escape/pascal-raw-read-saturation-meet-closure.md), [Fermat's bucket Möbius column erasures](https://github.com/eliottcassidy2000/abstract-structures/blob/04b52b5f83b94228e340b3d6b82ae46b096aad11/abstract-concepts/pascal-optimal-read-single-erasure.md), and [sign-sensitive linear extensions of the fixed witness](https://github.com/eliottcassidy2000/math/blob/263e553d9a70a67610df002477dd92538afe3dfc/research/gilbreath_pascal_saturated_lane_certificates_erasures_and_nested_orders_20261214.md), which distinguishes a chain of observations from a forbidden branching in the carrier.

```js
const wt=z=>{let k=0;for(;z;z&=z-1)k++;return k;};
const sub=(i,j)=>(i&j)===i;
function rankBits(Q,b,N){
 const q=Q.slice().sort((a,b)=>a-b),n=q.length;
 const B=q.map((v,i)=>q.reduce((z,w,j)=>z|(sub(v,w)?(1<<j):0),0)), D=[];
 function solve(t){let x=0;for(let i=0;i<n;i++)if(t>>i&1){t^=B[i];x|=1<<i;}return x;}
 for(let j=0;j<N;j++)D.push(solve(q.reduce((z,v,i)=>z|(sub(j,v)?1<<i:0),0)));
 return [solve(b),D];
}
function test(Q,b,N){
 const n=Q.length,[u,C]=rankBits(Q,b,N),m=wt(u);
 if(m<n-1)return false;
 if(m===n){
   if(C.some(x=>wt(x)>2))return false;
   const E=C.filter(x=>wt(x)===2);
   return !E.some(x=>E.some(y=>!(x&y)));
 }
 const z=((1<<n)-1)^u;
 if(C.some(x=>wt(x&u)>1+!!(x&z)))return false;
 const E=C.filter(x=>wt(x)===3).map(x=>x^z),F=C.filter(x=>(x&z)&&wt(x)===2).map(x=>x^z);
 return !E.some(x=>E.some(y=>!(x&y))||F.some(y=>!(x&y)));
}
let cases=0,robust=[];
for(let U=0;U<256;U++){
 const Q=Array.from({length:8},(_,i)=>i).filter(i=>U>>i&1),D=Array(1<<Q.length).fill(99);
 for(let y=0;y<256;y++){
  const b=Q.reduce((o,r,i)=>o|((wt(y & Array.from({length:8},(_,j)=>j).reduce((a,j)=>a|(sub(j,r)?1<<j:0),0))&1)<<i),0);
  D[b]=Math.min(D[b],wt(y));
 }
 for(let b=0;b<D.length;b++){cases++;if(test(Q,b,8)!==(D[b]>=Q.length-1))throw Error(JSON.stringify({Q,b}));}
 if(Q.some(x=>Q.some(y=>!Q.includes(x&y))))continue;
 for(let b=0;b<D.length;b++){
   const [u]=rankBits(Q,b,8);
   if(wt(u)<Q.length-2)continue;
   let ok=true;
   for(let t=0;t<Q.length;t++){
    const R=Q.filter((_,i)=>i!==t),c=(b&((1<<t)-1))|((b>>(t+1))<<t);if(!test(R,c,8))ok=false;
   }
   if(ok){const z=Q.length-wt(u);robust[z]=Math.max(robust[z]||0,Q.length);if(Q.length>3+(z===2?3:1))throw Error("size");}
 }
}

const P=[0,1,3,5,8,15];
let b=0;
for(let i=0;i<P.length;i++){let f=0;for(let j=0;j<P.length;j++)if(j!==1&&j!==5&&sub(P[j],P[i]))f^=1;b|=f<<i;}
const [x]=rankBits(P,b,16);
if(wt(x)!==4||P.some(i=>P.some(j=>!P.includes(i&j))))throw Error("sharp board");
for(let t=0;t<P.length;t++){
 const R=P.filter((_,i)=>i!==t),c=(b&((1<<t)-1))|((b>>(t+1))<<t);if(!test(R,c,16))throw Error("sharp erasure");
}
console.log({cases,robust,P,b});
```
