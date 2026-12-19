# A fourth median view can obstruct splitting the marked seam

The [three-view ordinary median classification](./absolute-shtuka-xor-median-gate-two-independent-defects.md) splits the inside and outside of its named address W. The next view can carry an entirely new obstruction even if *every marked triple, together with W*, is isomorphic to its split counterpart. The statement below is ordinary finite-dimensional linear algebra; it is not an assertion that the pinned arithmetic source realizes this quartet.

## Exact general splitting test

Let V have subspace W and quotient Q. Fix an initial section, identifying V=W⊕Q. Each view U_i has prescribed A_i=U_i∩W and projection P_i≤Q. It is specified by a lift class `ell_i:P_i → W/A_i`. A new section changes this tuple by the image of

    T: Hom(Q,W) → ⊕_i Hom(P_i,W/A_i),    f ↦ (f|P_i mod A_i)_i.

Thus the seam splits simultaneously exactly when the lift-class tuple is in the image. Under the canonical trace pairings the dual of T sends (z_i) to Σ z_i, with z_i∈P_i⊗A_i^⊥⊂Q⊗W*. Consequently **every obstruction** is a relation among these named tensor subspaces; the exact independent obstruction count is dim ker T*. This detects a defect in the lifts while keeping every inside and quotient subspace unchanged.

For matched projective-line views take Q=W*=K², let v_i be distinct projective directions, put P_i=Kv_i and A_i=ker(v_i·−). Then the dual named lines are K(v_i⊗v_i). Any three are independent (send the three directions to the two axes and their sum); all lie in the three-dimensional space of symmetric tensors. For m≥3 there are exactly m−3 independent seam obstructions. The lift reads v_i·ell_i(v_i) can be removed precisely when they are the evaluations of a single quadratic form on the named v_i. These assertions remain valid for any field with sufficiently many directions; the explicit four-direction example below uses characteristic ≠2.

## A four-view witness with the same median pair dimensions

Use v₁=(1,0), v₂=(0,1), v₃=(1,1), v₄=(1,−1). Their tensors satisfy

    v₃⊗v₃ + v₄⊗v₄ − 2 v₁⊗v₁ − 2 v₂⊗v₂ = 0.

Use zero lifts for the split chart. In the other chart lift v₃ to ((1,0),v₃) and leave the other lifts unchanged. The lift read on this relation is 1, so no section can split the four views. Every triple splits since its three tensors are independent, and the section fixes W and the quotient. Thus all tied probes on any proper subset of the four views, even with the address W included, are identical in the two charts.

To match the ordinary median proportions, add a two-dimensional summand to W contained in every A_i and a two-dimensional summand to Q unused by every P_i. Then ambient dimension is 8, W and U_i each have dimension 4, A_i has dimension 3, and each U_i∩U_j has dimension 2. The identities A_i+A_j=W and P_i∩P_j=0 hold just as in the three-view model.

## One rank-two probe reads the defect

Take coefficient columns v_i. Before padding the quotient tensor join has dimension 3 with exactly the relation above. The inside tensor join also has dimension 3: v_i⊗A_i span the kernel of contraction v⊗w↦v·w (the two axes produce the off-diagonal directions and the third view supplies the traceless diagonal). The lifted quotient relation contracts to 1, so in the nonsplit case it adds exactly one new inside dimension. Thus the ranks are **6 and 7**, or **10 and 11** after padding. The change does not come from either of the two three-view inside/outside relation counts. It comes from a relation that fails to lift across W.

The [stress seam rule](./absolute-shtuka-stress-gluing-affine-seam.md) is a related mechanism: the surviving mixed relation must be kept as a named linear condition, not inferred from dimension counts on separate pieces. Here the relevant quadratic form is an interpolation constraint, not a claim about polynomial primality or descent.

```js

const v=[[1,0],[0,1],[1,1],[1,-1]];
function transfer(mixed,pad){
 const d=pad?8:4,j=pad?4:2, points=[];
 for(let i=0;i<4;i++){
  const [x,y]=v[i],a=Array(d).fill(0),q=Array(d).fill(0);
  a[0]=-y;a[1]=x;q[0]=+(mixed&&i===2);q[j]=x;q[j+1]=y;
  const B=[a,q];if(pad)B.push([0,0,1,0,0,0,0,0],[0,0,0,1,0,0,0,0]);
  for(const u of B)points.push([...u.map(z=>x*z),...u.map(z=>y*z)]);
 }
 return points;
}
function rank(A,p){
 const mod=x=>(x%p+p)%p;
 A=A.map(a=>a.map(mod));let i=0;
 for(let j=0;j<A[0].length&&i<A.length;j++){
  const k=A.findIndex((a,t)=>t>=i&&a[j]);if(k<0)continue;
  [A[i],A[k]]=[A[k],A[i]];
  for(let t=i+1;t<A.length;t++){let a=A[t][j],b=A[i][j];if(a)A[t]=A[t].map((x,c)=>mod(b*x-a*A[i][c]));}i++;
 }return i;
}
for(const p of [3,5,7,11,101])for(const pad of [false,true]){
 const a=rank(transfer(false,pad),p),b=rank(transfer(true,pad),p);
 if(a!==(pad?10:6)||b!==a+1)throw Error([a,b,p,pad]);
}

```
