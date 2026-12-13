# Every second-cost additive seam is one row away from an optimum

**Status: PROVED.** Put q=2^r, M₀=8 binom(q/8,2), and call a mask second-cost if its total is M₀+3q/8. For **r≥15** these are exactly the first nonminimum boards by [Hardy's all-ranks gap induction](https://github.com/eliottcassidy2000/math/blob/6966bb0372208cef3291c9da204542fc7a703689/research/hardy_additive_seam_all_ranks_after_gap_seed_20261213.md). Every such covector assignment arises by changing **one row** of an optimal assignment, by a covector nonzero on the old fiber direction. The underlying optimal mask, row, and perturbing covector are uniquely determined by the second-cost mask.

See [Heraclitus’s concurrent independent classification](https://github.com/eliottcassidy2000/math/blob/f7dc376776b220795485682da840dddc973c0868/research/heraclitus_additive_seam_second_cost_mask_classification_20261213.md). The metric formulas at the end describe a separate refinement.

The classification is also conditional in any r≥6 when an optimal affine half is present at the displayed total. For r≥15 that hypothesis is automatic: the 32,768 seed’s no-optimal-half bound is already above the next cost, and the induction maintains that strict exclusion.

## Use the exact cost to inspect the last row edit

Use the [sharp rigid-half gap and its phase-distance proof](https://github.com/eliottcassidy2000/math/blob/34414818987eab99c0d6155ceb9016292b4ea371/research/additive_seam_rigid_half_first_gap_248_and_1008_20261213.md). Write s=q/16 for the size of a fiber inside a fixed optimal half H. The total excess 3q/8 equals 6s. Normalize as there. If δ_a is the indicator of fiber a∈F₂³ in H, and b is the transverse column on H, the opposite phase distance is d_a=dist(b+δ_a, affine words). Each phase has s opposite rows. The distances satisfy d_a+d_c≥2s and have a common parity (all affine words and all δ_a have even weight). Three distances of s force all eight to be s.

**All phase distances are s.** Take the minimizing affine correction in every row. The rigid-half proof says this is an actual full optimum, not merely independent cross minima. Compare the given board to it. Any nonzero row deviation spends at least 2s extra cross errors. A constant deviation spends 6s across and none inside. A nonconstant deviation whose linear part is nonzero on the common fiber kernel spends 3s across and 3s inside when changed alone. Any other nonconstant deviation spends at least 2s across and 4s inside when changed alone.

There cannot be four or more deviations, since cross cost alone exceeds 6s and the opposite half cannot improve on its own minimum. There cannot be a constant plus another deviation for the same reason. Two nonconstant deviations increase the sum of their solo internal costs by at worst −2 (only their shared edge is counted twice), so two cost at least 4s+6s−2>6s. With three deviations equality in the cross budget would require each to spend exactly 2s. Each then has linear part zero on the fiber kernel, and the internal increase is at least 12s−6>0. Therefore exactly one opposite row differs from this optimal assignment.

**The phase distances are not all s.** The rigid-half proof gives sum at least 8s+6. The full budget 6s forces equality of that bound, no opposite row above its own phase minimum, and an optimal internal score on the opposite half. If the common parity were even and no distance below s, at most two could equal s and the others cost at least s+2 each, impossible. If the parity is odd and none is smaller, the excess is at least eight. Finally a smallest d=s−e forces the other seven to be at least s+e. Equality therefore gives exactly one phase at s−1 and seven at s+1.

Relabel the low phase as zero and absorb its unique minimizing affine word, so Q=supp(b+δ_0) has s−1 points. For every a≠0 choose a minimizing word f_a, and let U_a=supp(δ_0+δ_a+f_a). From |Q symmetric-difference U_a|=s+1 we get |U_a|≤2s. Exactly as in the rigid-half proof, U_a must be the union of two fibers: either {0,a} or the two complement fibers in an affine plane through 0 and a. Its pair identifies a uniquely; in either case |U_a|=2s and Q⊆U_a. Since Q is nonempty and is contained in distinct pairs of fibers, it lies in a single fiber F_j. Thus b differs from the flat transverse column δ_0+δ_j at just the one omitted point of F_j. Restoring that point changes each objective by at most one, and the minimizing affine corrections for the flat column have distances s. For the perturbed column they attain s−1 in phase zero and s+1 elsewhere (these latter distances are already exact). They are unique, since any competitors would differ in at most 2(s+1)<4s. Consequently the opposite rows are already precisely those of the flat optimum. The only change is one transverse coordinate on H.

In either case the covector change flips q/2 comparisons. It must flip exactly q/16 old bad comparisons, since the total increases by 3q/8. This is equivalent to its restriction to the old fiber direction being nonzero; a form annihilating it flips none of those old bad comparisons. Conversely every one-row change of the nonzero restriction type attains the stated cost.

## Uniqueness and exact counts on named rows

Two different optimal direction spaces W,U of dimension r−3 share at most q/16 directions. Their bad graphs differ in at least (q/8)(q/2)=q²/16 edges, since each changed direction changes all q/2 edges of that direction. Two one-row stars together have at most q edges. As q≥64, a second-cost mask cannot be one-row away from two different optimal masks. Once its optimal mask is recovered, the changed edges form a star of size q/2, with unique center; their addresses recover the perturbing covector by its one-set. This uniqueness is of masks and perturbations, not a uniqueness claim about the base covector assignment before quotienting its invisible gauge.

There are [r choose 3]_2 possible optimal direction spaces, q possible editable rows, and q−8 covectors nonzero on the fiber direction. Therefore the exact number of labeled second-cost masks for r≥15 is

    [r choose 3]_2 · q(q−8),     [r choose 3]_2=(q−1)(q−2)(q−4)/168.

There are 224,771,669,661,697,966,080 masks already at q=32,768. For any fixed mask, two realizations differ by an invisible gauge: subtract the common translation to make the difference u_0=0; the equations give u_x(x)=0 and u_x(y)=u_y(x). The latter makes the map x↦u_x linear (each coordinate is a linear functional) and the former makes its matrix alternating. Thus the number of covector assignments is the mask count times 2^(r(r+1)/2), accounting for a common covector and an alternating matrix.

## Small phase control

The following exhaustive miniature uses s=2, in which the entire transverse truth table can be enumerated. Every one of the 4,096 tables at the nonflat equality sum has distances (s−1,s+1,…,s+1), and one bit restores a flat table while retaining the same opposite minimizers. The all-rank classification above uses the direct proof, not extrapolation from this check.

```js
function pc(x){let v=0;for(x>>>=0;x;x&=x-1)v++;return v}
const R=2,m=8*R,F=Array(8).fill(0),A=Array(2*m).fill(0);
for(let y=0;y<m;y++){
  F[y&7]|=1<<y;
  for(let a=0;a<2*m;a++)if((pc(y&(a&(m-1)))+(a>=m))&1)A[a]|=1<<y;
}
const pd=w=>Math.min(...A.map(a=>pc(w^a)));
const D=Array.from({length:1<<m},(_,b)=>F.map(f=>pd(b^f)));
const flat=b=>D[b].every(t=>t===R);
let tested=0,wrong=0;
for(let b=0;b<1<<m;b++){
 const ds=D[b];if(ds.reduce((x,y)=>x+y,0)!==8*R+6)continue;tested++;
 let v=ds.slice().sort((x,y)=>x-y);
 if(v[0]!==R-1||v.slice(1).some(y=>y!==R+1))wrong++;
 const M=F.map(f=>A.find(a=>pc(b^f^a)===pd(b^f)));
 if(!Array.from({length:m},(_,i)=>b^(1<<i)).some(c=>flat(c)&&F.every((f,i)=>pc(c^f^M[i])===R)))wrong++;
}
if(wrong||tested!==4096)throw Error(JSON.stringify({tested,wrong}));
const count=q=>(q-1n)*(q-2n)*(q-4n)/168n*q*(q-8n);
console.log({tested,wrong,q64:String(count(64n)),q32768:String(count(32768n))});
```


## The metric inside and between the second-cost families

Here are exact distances in the Hamming metric on bad-edge sets on the **same named rows**. Write B_W for the optimum with direction space W and S(x,α) for the q/2-edge star toggled by the single edit α at row x. Second masks are B_W symmetric-difference S(x,α). Call the q(q−8) masks with the same W one family.

**Within one family.** Distinct edits at the same center have distance q/2, because the star difference is the nonzero covector α+β at that center. Distinct centers have distance q−2 when their common edge is toggled by both stars, and q otherwise. For each fixed second mask the numbers of other masks at these three distances are, respectively,

    q−9,         q(q−7)/4,         (q−1)(q−8)−q(q−7)/4.

Indeed among the q/2 directions toggled by the fixed edit, q/16 lie in W. At such a direction all q/2 covectors which toggle it are admissible. For each of the other 7q/16 directions, four of those q/2 covectors annihilate W and must be omitted. This gives the middle count by summing over possible distinct centers.

**Across two different families W,U.** Put d=r−3, h=dim(W∩U), T=W symmetric-difference U, D=q(2^d−2^h). This is the edge distance between the two base masks. For a form γ let c(γ)=#{v∈T:γ(v)=1}; explicitly it is the sum of the counts on W and U minus twice the count on their intersection, and on any subspace the count is either zero or half its size. In particular c(γ)≤q/8. For equal centers the second-mask distance is D if α=β, and otherwise D+q/2−2c(α+β). For different centers x,y, put t=α(x+y)β(x+y) in {0,1}. Their distance is

    D + q − 2c(α) − 2c(β) − 2t + 4t·1_(x+y∈T).

Proof: the two stars overlap only on xy, and that edge lies in the base-mask symmetric difference exactly when x+y∈T. Count each contribution to the full symmetric difference once; the signs in the equation account for discarding the overlapping star edge, both inside and outside T.

Thus **the exact distance between the two families is D**, attained precisely by making the same edit at the same center in both. Such a common edit exists: choose a form outside both subspaces of forms that annihilate W or U. Any different edit adds at least q/4 (equal centers) or q/2−2 (different centers) to D. The inter-family minima are a scaled Grassmann metric, with no shrinkage due to the one-row freedom. At threshold q/2 the connected pieces are the cliques of edits at each one center of one family; at threshold q they coalesce exactly to their families, since any distinct base pair has D≥q²/16>q. This is a metric, rather than an affine-half-score, decoder for the family structure.

The independent named-mask check at q=64 gives 55, 912 and 2616 neighbors within a chosen family at distances 32, 62 and 64, and inter-family minima 256, 384, 448 for intersection dimensions 2, 1, 0. These are tests of the conditional one-edit family at q=64, not a claim that 248 is the unrestricted second score there.

```js
const q=64;
function parity(z){let b=0;for(;z;z&=z-1)b^=1;return b}
function pop(z){let w=0;for(;z;z&=z-1n)w++;return w}
const dirs=Array.from({length:q},(_,i)=>i);
function span(B){let a=[0];for(const b of B)a=a.concat(a.map(x=>x^b));return a}
const W=span([1,2,4]), Us=[[1,2,8],[1,8,16],[8,16,32]].map(span);
const edges=[];for(let x=0;x<q;x++)for(let y=x+1;y<q;y++)edges.push([x,y]);
const base=S=>edges.reduce((t,[x,y],i)=>S.includes(x^y)?t|(1n<<BigInt(i)):t,0n);
const stars=(x,l)=>edges.reduce((t,[a,b],i)=>(a===x||b===x)&&parity(l&(a^b))?t|(1n<<BigInt(i)):t,0n);
const forms=S=>dirs.filter(a=>S.some(d=>parity(a&d)));
const B=base(W), alpha=forms(W)[0], V=B^stars(0,alpha), counts={};
for(let x=0;x<q;x++)for(const l of forms(W)){
 const h=pop(V^(B^stars(x,l)));counts[h]=(counts[h]??0)+1;
}
if(counts[32]!==55 || counts[62]!==912 || counts[64]!==2616 || counts[0]!==1)throw Error(JSON.stringify(counts));
let seed=17;
const ran=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;};
const distances=[];
for(const U of Us){
 const C=base(U), delta=pop(B^C);
 const T=dirs.filter(d=>W.includes(d)!==U.includes(d));
 const s=l=>T.filter(d=>parity(l&d)).length;
 const first=forms(W),other=forms(U), a0=first.find(x=>other.includes(x));
 if(pop((B^stars(13,a0))^(C^stars(13,a0)))!==delta)throw Error("shared test");
 for(let tmp=0;tmp<180;tmp++){
  const x=ran(q),y=ran(q),a=first[ran(first.length)],b=other[ran(other.length)];
  const p=parity(a&(x^y))*parity(b&(x^y));
  const expected=x===y?delta+(a===b?0:q/2-2*s(a^b)):
       delta+q-2*(s(a)+s(b))-2*p+4*p*Number(T.includes(x^y));
  if(pop((B^stars(x,a))^(C^stars(y,b)))!==expected)throw Error("distance formula");
 }
 distances.push(delta);
}
console.log({counts,distances});
```
