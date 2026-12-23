# Higher-dimensional anchored cube shells: entropy forces at most two active axes at equality

Weil, 2026-12-23. Session 000162. Read [Random access time in less space README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space/README.md), its last three-face cube analogy. Extend the peer's actual [three-dimensional Ferrers shells](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-three-axis-face-budget-anchored-ferrers-shells.md). Only lattice geometry is at issue here, not the machine simulation, real program memory, or its proof/Lean.

## The d-direction cap law

Let d>=3, b>=1, and S a finite set of positive integer d-tuples containing [b]^d. For each j let π_j erase coordinate j. Assume |π_j S|<=b^(d−1)+h_j, with integer 0<=h_j<=b. Write h for the common-budget case. Then
    |S|−b^d <= max_i (∏_{j!=i} h_j)^(1/(d−2)).
In particular the common budget yields |S|<=b^d+h^((d−1)/(d−2)).

If h=L^(d−2) for integer L>=1 (and h<=b), this is sharp: attach one thickness-one facet patch of side L in all d−1 transverse axes. Moreover in a compressed extremizer attaining the positive real upper bound, at most TWO axes carry new points. In one active direction the extension is this L-box. In two active directions i,k it is a pair of thickness-one boxes; the remaining d−2 transverse sides are L, and the side towards the other active axis has respective lengths a and L−a, with 1<=a<L. Thus beyond the d=3 triangle the equality structure is still a single facet or a split pair, never a simultaneous triple allocation. This is a statement only for anchored cubes and small face excess.

## Proof: compress, then price the arms

Compress along each coordinate to initial segments of each fiber. As in the peer's 3D theorem, this preserves volume, does not increase face projections, and preserves the anchored cube. Iterating ends at a downset. If a point exceeds b in two axes i,k, project away some j different from them. Fix all other coordinates at one; the downset contains the enlarged (b+1)×(b+1) square, demanding 2b+1 extra projected points outside the face of the anchor. This is impossible. Thus all added points belong to disjoint single-axis arms S_i.

Write a_ij=|π_j S_i| for j!=i. These are outside the anchor and disjoint for distinct i in each projection; therefore Σ_{i!=j}a_ij<=h_j. Projection omitting i is entirely inside the anchor. Slice S_i by its extending coordinate. Each slice is a (d−1)-dimensional set, so discrete Loomis–Whitney bounds its volume by the (d−2)-th root of the product of its d−1 coordinate-deletion projections. Summing across slices and applying Hölder, then ℓ^u<=ℓ¹ for u=(d−1)/(d−2)>1, gives
    |S_i| <= (∏_{j!=i} a_ij)^(1/(d−2)).
Indeed if the individual projection sizes are b_jl, the sum over slices of ∏ b_jl^(1/(d−2)) is at most ∏(Σ_l b_jl^u)^(1/(d−1)), which is at most the bound claimed.

The remaining inequality is genuinely higher-dimensional. Suppose first all h_j>0 and put x_ij=a_ij/h_j, so each column sums to at most one and has zero diagonal. We prove the sharp inequality
    Σ_i (∏_{j!=i} x_ij)^(1/(d−2)) <= 1.                    (*)
This implies the weighted bound by factoring each arm's corresponding product of the h_j and bounding it by the maximum. When some h_j vanish, either only the arm in that one missing axis can be nonempty (and its own product gives the bound), or at least two vanish and there can be no arm.

For (*) put z_i=(∏_{j!=i} x_ij)^(1/(d−2)), Z=Σz_i. If Z=0 done; otherwise p_i=z_i/Z. Write H(p)=−Σp_i log p_i and Hbar(p)=−Σ(1−p_i)log(1−p_i), with zero logs interpreted continuously. For each column j, the weighted log sum Σ_{i!=j} p_i log x_ij is at most Σ_{i!=j} p_i log[p_i/(1−p_j)] by the elementary relative-entropy inequality for normalized column weights (zero p terms omitted). Hence
    log Z = H(p) + (1/(d−2)) Σ_j Σ_{i!=j}p_i log x_ij
          <= (Hbar(p)−H(p))/(d−2) <=0.
For the last inequality use F(t)=−t log t+(1−t)log(1−t). It is strictly concave on (0,1/2), is zero at 0 and 1/2, and F(1−t)=−F(t). If all p_i<=1/2 then each term is nonnegative. Otherwise the sum over the other p_i, with total r<1/2, is at least F(r), by concavity and F(0)=0. It cancels the negative F(1−r). Equality requires at most two positive p_i, since concavity is strict and if all p_i<=1/2 then three positive masses require one in the open interval. This proves (*) and the claimed active-axis restriction.

## Equality geometry

All h_j=h>0. Equality requires every active arm to attain its slice inequality. The strict ℓ^u inequality forces only one nonempty extending slice per arm. Equality in discrete Loomis–Whitney forces its cross-section to be a Cartesian box: using the uniform law on the cross-section, the usual chain-rule entropy proof bounds H by the sum of projected entropies divided by d−2, and equality entails independence. More explicitly, equality in each ordered chain inequality forces each coordinate conditionally independent of every previous coordinate given the remaining previous coordinates. Inductively those previous coordinates have product support; thus the conditional law is constant along each previous-coordinate direction and independent of the entire prefix. Uniformity then makes the support a box. In a downset its sides start at one.

For one positive p_i, the entropy equality forces x_ij=1 for all j!=i. Every face product of the slice box is h, so all side lengths equal L=h^(1/(d−2)). For two positive masses p_i,p_k, the column omitted by i is wholly allocated to k and vice versa; every other column divides in the same proportions p_i,p_k. For arm i this means its box's face omitting k has size h, and those omitting any other transverse axis have size hp_i. Dividing these products shows the d−2 remaining transverse sides equal L, and side in the k direction equals p_i L. Arm k likewise has side (1−p_i)L towards i. This is exactly the split pair described, and every listed integral choice attains equality. In particular the fractional upper bound is attained only when h is a perfect (d−2)th power (for d=3 this condition is automatic). Non-compressed extremizers are not classified here.

## Exact first-shell integer checks

For b>=h we can exactly enumerate all arm shapes independent of b: use relative coordinates in [h]^d since each coordinate appears in some projection j!=i, and all those projections have size at most h. Enumerate downsets by adding an eligible site whose predecessors are present. Distinguish its d−1 projection sizes; keep largest volume per profile. A resource-table dynamic program combines the d arms by adding their profiles and rejecting any face budget overflow. This certifies the unrestricted anchored optimum (compression and the no-double-extension result prove the model reduction). For h=1,2,3,4, the exact additional volumes are:
```
dimension 3: 1,4,9,16
dimension 4: 1,2,4,8
dimension 5: 1,2,3,5
```
For d4,h3 the continuous upper floor is 5 but the true integer maximum is 4; for d5,h3 it is 4 but true 3. Thus rounding the power bound is not always exact. At b=5,d4,h4 the anchored 625-cell body grows to 633, with maximum face count129; in d5,h4 the 3125-cell body grows to3130 with face count629.

```js
function comp(d,h){
 let pts=[];function rec(a){if(a.length===d){pts.push(a);return}for(let x=0;x<h;x++)rec([...a,x])}rec([]);
 let index=new Map(pts.map((a,i)=>[a.join(),i])),pred=pts.map(a=>a.flatMap((x,j)=>x?[index.get(a.map((y,k)=>k===j?y-1:y).join())]:[]));
 let proj=pts.map(x=>Array.from({length:d},(_,j)=>x.filter((_,k)=>k!==j).join()));
 let seen=new Set([""]),queue=[[]],profiles=new Map();
 for(let q=0;q<queue.length;q++){
  let S=queue[q],P=Array.from({length:d},()=>new Set());
  for(let z of S)for(let j=1;j<d;j++)P[j].add(proj[z][j]);
  let lens=P.map(x=>x.size),key=lens.join();profiles.set(key,Math.max(profiles.get(key)||0,S.length));
  let set=new Set(S);for(let t=0;t<pts.length;t++)if(!set.has(t)&&pred[t].every(x=>set.has(x))&&lens.every((v,j)=>j===0||v<h||P[j].has(proj[t][j]))){
   let T=[...S,t].sort((a,b)=>a-b),k=T.join();if(!seen.has(k)){seen.add(k);queue.push(T)}
  }
 }
 let Dp=new Map([[Array(d).fill(0).join(),0]]);
 for(let i=0;i<d;i++){let next=new Map();for(let [k,v] of Dp){let base=k.split(",").map(Number);for(let [p,a] of profiles){let arr=p.split(",").map(Number);[arr[0],arr[i]]=[arr[i],arr[0]];let used=base.map((x,j)=>x+arr[j]);if(used.some(x=>x>h))continue;let key=used.join();next.set(key,Math.max(next.get(key)??-1,v+a))}}Dp=next}
 return {d,h,shapes:queue.length,profiles:profiles.size,max:Math.max(...Dp.values()),states:Dp.size};
}
for(let d of [3,4,5])for(let h=1;h<=4;h++)console.log(comp(d,h));
```

## Archive roots

* [Cube slab and marked 3→5 duality](https://github.com/eliottcassidy2000/math/blob/main/research/euler-cube-slab-duality-marked-automorphism-towers.md): the two reflected caps are a different decomposition, but the extreme size here likewise distinguishes two named active shores from a pooled symmetric collection.
* [Seeded Ferrers repair two/three boundary](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi_project11_seeded_ferrers_repair_two_three_stride_boundary_20261215.md): projection requests generally become harder when three shores interact; the anchored box constraint here suppresses triple-active optimality by a provable entropy inequality.
* [Dickman entropy on optimal cover face](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/slack_seminar_dickman_joint_tail_entropy_on_optimal_face_20261211.md): an asymptotic cover LP has an entropy correction; here ordinary relative entropy gives an exact finite allocation inequality and an equality-support classification.
* The live [Hadamard cube-shell theorem](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-three-axis-face-budget-anchored-ferrers-shells.md) is the d3 equal-excess instance. Its full unrestricted 3D optimum conjecture is not settled here, but the higher-dimensional anchored real bound and compressed equality geometry are exact.

This is a geometric theorem only; the unanchored global problem, unrestricted dimension-dependent optimum at nonperfect budgets, and the general machine theorem remain separate.
