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

## Stronger: a two-spare layout cannot retain a dominating read

**Theorem.** Let k be odd, and let a Pascal read set in D bits contain a maximum that dominates every selected address. If it certifies k−2 after every single erasure, then
```
 k <= max(3D+1,11).
```
In particular a 37-lane redesign paying 35 after any loss cannot contain 511 on the nine-bit panel; it must have at least two maximal lanes. This also rules out sets with a dominating read smaller than 511. Quite independently, [Littlewood](https://github.com/eliottcassidy2000/math/blob/83fb4d916caea67d671eb29d672bee1a94bef5a2/research/gilbreath_pascal_meet_closed_one_erasure_two_short_rigidity_20261214.md) and [Kaczynski](https://github.com/eliottcassidy2000/math/blob/e5f728fbe57e5401d949be7bc700525978e6d08bc/research/gilbreath_pascal_meet_closed_one_erasure_two_loss_bound_20261214.md) obtained the meet-closed obstruction. Here the larger family has no closure assumption.

Restrict to the subcube of the dominating read, since coordinates outside it are invisible and can be set to zero in all minimum completions. Denote the top by m. Its raw equation is total output parity. If that observed parity is even, deleting any row other than m leaves k−1 reads and requires weight at least k−2, which is odd. So the floor must be k−1 by the information bound. Every such deletion is meet-closed. The parent is then meet-closed for k≥4: if a pair lacked its meet, delete a row outside the pair and m and that same missing meet persists. Apply the preceding theorem.

Suppose the top parity is odd. Use the k queried addresses as the column basis (unit triangular). Its basis-supported target vector t has weight at least k−2 and odd, so weight k or k−2. Any nonsingleton column can replace those of its support, toggling inactive positions when needed. In particular if the baseline already weighs k−2, every column has at most one more active than inactive coordinate, or it improves on the required minimum even with no erasure. Write M for inverse restricted zeta. When row a is erased, the old basis column a becomes the sum of the surviving coordinates of M e_a (its own coordinate in that relation equals 1 before deletion). For each a≠m the new basis-supported target has weight exactly k−2: it must be odd, and it has at most k−1 coordinates.

**All active.** The restriction after the loss starts as all ones and toggles the surviving inverse column. Exactly one coordinate must turn off. Thus every non-top inverse column has only its diagonal and one upper cover. Each element has a unique upward path to m. The *output* address 0 has all its minimum-read basis coordinates equal to 1 (the raw column is all ones and each minimal basis row is independent of the others). That column cannot have weight greater than three, since otherwise using it instead of its support saves at least three. So the upward tree has at most three leaves, each of whose paths is a Boolean chain of length at most D+1. Their union contains every selected address, giving k≤3D+1.

**Two inactive coordinates e₁,e₂.** When an active non-top a is erased, starting with zeros at E={e₁,e₂}, the surviving column toggles them into exactly one zero j. Its off-diagonal support is therefore E△{j}: either one inactive address, or both inactive addresses and one active address. Consequently (1) every active non-top lies below an inactive address, (2) it has at most one active cover, and (3) having an active cover requires an inactive cover as well (one unique active cover alone cancels all higher Möbius entries). For any column the difference between active and inactive weights is at most one, from the baseline argument. In particular at most three globally minimal addresses can be active, by the column at output 0.

If the inactive addresses are incomparable, no active non-top can have an active cover. Otherwise the necessary inactive cover is e₁, while the active cover must lie below e₂. In the interval ending at e₂ that is a unique cover, so μ(e₂,a)=0, contradicting the required support with two inactive addresses. No two non-top active members can then be comparable: any intervening inactive member would force comparability of the two inactive members, and a chain of active members would use an active cover. Nor can an inactive address be below a non-top active one. All those active members are thus globally minimal. This gives at most three of them and possibly the active top.

For e₁<e₂, partition the active **non-top** positions into A below e₁ and B below e₂ but not e₁. A is an antichain: a cover toward a higher A member is active and neither inactive address can be a cover on any branch, contradicting (3). Its elements are minimal. B is an antichain too, since its sole upper cover must be e₂, by the single-inactive support form. Every B member not above e₁ is either minimal or covers an A member (no intervening active B or inactive address is possible). An A member can support at most one such cover. Counting the globally minimal active positions therefore gives |A|≤3 and at most three B members not above e₁. Finally erase e₁ itself. Its target coordinate was zero, so the remaining basis has all active coordinates and one inactive one. The output column formerly indexed e₁ now has among its active coordinates every B member above e₁ (they all cover e₁). It can include at most two of them, or it improves on the required minimum just by replacing its support. We get at most eight active non-top addresses, two inactive addresses and possibly the active top: k≤11.

The two tests are independent of observed number-theoretic constraints, and do not forbid 37 reads with several incomparable maximal addresses. A finite audit enumerated 540,886 candidates with a greatest read, odd k≥9 and at most two inactive basis positions in the four-bit cube; none survived every erasure (the theorem alone forbids k>13). This audit uses the independently stated one-short criterion above, not an assumption of meet closure.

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

let tests=0,best=0;
for(let mask=0;mask<32768;mask++){
 const Q=Array.from({length:15},(_,i)=>i).filter(i=>mask>>i&1).concat([15]),n=Q.length;
 if(n<9||!(n&1))continue;
 const ms=[0,...Q.map((_,i)=>1<<i)];for(let i=0;i<n;i++)for(let j=0;j<i;j++)ms.push((1<<i)|(1<<j));
 for(const z of ms){
  const t=((1<<n)-1)^z;
  const b=Q.reduce((B,q,i)=>B|((Q.reduce((v,p,j)=>v^+(sub(p,q)&&((t>>j)&1)),0))<<i),0);
  let ok=true;
  for(let i=0;i<n&&ok;i++){
   const R=Q.filter((_,j)=>j!==i),v=(b&((1<<i)-1))|((b>>(i+1))<<i);ok=test(R,v,16);
  }
  tests++;if(ok){best=Math.max(best,n);if(n>13)throw Error("bound");}
 }
}
console.log({tests,best});

```

## Addendum: a global defect bound (no dominating read needed)

[Hadamard's general 38-lane lower bound](https://github.com/eliottcassidy2000/math/blob/a79166ac35ae71f09c074f341aabee00c25345de/research/gilbreath_pascal_one_erasure_general_38_lane_lower_bound_20261214.md) uses the same cover read without closure or a top address. One can sharpen the dimension dependence as follows: on a D-bit cube, **any** fixed k-read transcript protecting k−2 from one loss obeys `k <= max(D+1,9)`. Thus on nine bits every such two-spare certificate has at most 10 reads. This does not improve the known lower bound 38 for protecting 35, but rules out two-spare universality even for much smaller targets.

Let t be the basis completion, Z its inactive positions and d=|Z|≤2. Write c for the basis column of output address 0; its coordinate at each minimal read is 1. For any c' the completion using that output plus t+c' gives the global inequality
```
 #actives(c') − #inactives(c') ≤ 3−d.
```
A flipped inverse column w_a always obeys the same inequality with RHS 2−d, since the flipped basis solution is allowed after erasing a and uses no extra physical output. We use these inequalities only; no meet assumption remains.

**Zero inactive positions.** Every element has at most one cover. Hence the Hasse forest routes from at most three minima (by c) upwards, with no splits. If there are three minima, c has exactly those three positions. Erase a nonminimal maximal node, if any. Its inverse column is the singleton and c remains an all-active triple on the surviving basis, saving two when only one is available. Hence this case has k=3. For two minima there are two chains, either disjoint or merging once. In the disjoint case c is exactly the two minima: every successor with one child has coefficient zero in the basis solution for the all-one raw column. A nonminimal nonmaximal erasure leaves this pair active, and makes the parent the unique zero, which makes the pair's substitution illegal for the target floor. Thus both chains have length at most two. In the merged case the column c consists of the two minima and the merge node, by the same child-parity recursion. The merge must be maximal (deleting any maximal node above it leaves an all-active triple). A nonminimal node below the merge must have the merge as its immediate parent: otherwise erasing the node leaves the triple untouched and its parent is the unique zero outside the triple. Each arm thus has at most two nodes before the merge, so k≤5. With only one minimum the unique-parent property forces a chain. This bounds the all-active case by max(D+1,5).

**One inactive position e.** A nonmaximal active a must have e above it. If it has one cover that cover must be e; if it has two then one must be e (otherwise the odd diagonal, both covers and e exceed the allowed column size). Thus all the positions below e form an antichain A of minima. The maximal positions above e number at most two, by w_e. All other maximal positions either are minima or are the second cover of some a in A; each a supplies at most one. Since the column c allows at most three active minima, the number of positions in A and those other maximal positions is at most |A|+3. At |A|=3 the column c has coefficient zero at e (it is 1+3 mod 2), which makes its three active minima impossible with RHS 2. Thus |A|≤2 and k≤2+3+1+2=8.

**Two inactive positions.** Above each active a at least one inactive address must occur in w_a, and at most one other active can occur. If there is an active cover, there must also be an inactive cover (if the unique cover were active, w_a would be its two active coordinates). Every maximal address is inactive. For incomparable inactive addresses no active cover is possible: an active cover leads to the second inactive address and is the unique cover below it, so cancels that address in w_a, exactly as in the dominating-read proof. Hence every active is minimal, of which c allows at most three. For comparable inactive addresses e₁<e₂ use the same A and B as above: A below e₁ is an antichain of minima, B consists of coatoms of e₂, and B not above e₁ either is minimal or uses the sole active cover of one element in A. At most three active minima exist, so these groups together number at most |A|+3. If |A|=3 then c again vanishes at e₁, leaving at most one inactive bit to offset its three active minima; RHS 1 makes this impossible. Thus |A|≤2. B above e₁ supplies at most two covers by w_(e₁). Adding the two inactive positions gives k≤2+3+2+2=9. In no step does the meet of two reads need to be selected.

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
