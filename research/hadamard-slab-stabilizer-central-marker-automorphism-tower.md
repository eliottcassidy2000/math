# Keep the unused shore: ordinary automorphism towers with central markers

[Lagrange's six-coordinate cubic gauges](https://github.com/eliottcassidy2000/math/blob/9d963db6dae7bbc489de81b45f8f86857d25e5a8/research/lagrange-ten-slab-six-name-cubic-gauge-classification.md) have named-support stabilizers C2, C3, S3, S3. Now keep the other four names: the intrinsic support implies the ambient coordinate stabilizer is the named-support group times S4. We keep ordinary Aut distinct from the coordinate stabilizer or a signed/projective quotient.

**Consequence.** S4×C2 stays S4×C2 under ordinary Aut, and is *not* complete: the sign on S4 shears the central C2. S4×C3 goes to S4×C2 and stays there. The two S4×S3 cases are already complete.

There is an exact marker hierarchy. For H_r=S4×(C2)^r, start at rung zero. The first complete rung is:
- r=0: zero;
- r=1: never (abstractly fixed but noncenterless);
- r=2: two, through S4² to S4 wr C2;
- r=3: two, through S4×AGL(3,2) to S4×(W⋊GL(3,2)), with W an indecomposable four-dimensional module;
- r>=4: one, namely S4×AGL(r,2).

## First rung and the stable tail

The center of H_r is characteristic; its quotient is the complete S4. All shears factor through the sign character, so Aut(H_r)=S4×AGL(r,2). For an elementary abelian module V with faithful linear complement G and characteristic translation subgroup, the usual split semidirect computation gives Aut(V⋊G)=Z¹(G,V)⋊N_GL(V)(G): after fixing the linear action, the possible shifts of the complement are exactly cocycles. This is the cohomological distinction discussed for affine examples in [the affine automorphism reference discussion](https://mathoverflow.net/questions/215845/automorphism-group-of-the-affine-groups-agln-q-asln-q); the cases here are verified below.

For r>=4 the translation subgroup is the 2-core, since GL(r,2) is simple. With t_ij=1+E_ij, a cocycle d satisfies (d(t_ij))_j=0 by the order of t_ij. For any l distinct from i,j, choose k distinct from i,j,l. The commuting relation for t_ij,t_kl forces (d(t_ij))_l=0, because its two sides are respectively multiples of e_k and e_i. Hence d(t_ij)=a_ij e_i. Applying the cocycle identity to (t_ij t_jk)^2=t_ik forces a_ik=a_jk, so d(t_ij)=(t_ij−1)v for one vector v. The transvections generate. Thus AGL(r,2) is complete. These affine groups are directly indecomposable: every nontrivial normal subgroup meets the faithful translation subgroup, whose standard module is irreducible. Products of the distinct centerless directly indecomposable factors used here have componentwise Aut; this follows from uniqueness of centerless direct factors, or by projecting commuting direct factors onto each factor.

## Why four marks are not needed at the exceptional third rank

Put G=GL(3,2), V=F2³. The replay below gives 16 cocycles, 8 principal, so W=Z¹(G,V) has dimension four. Under the natural conjugate action of G on cocycles,
`
   (g·c)(h)−c(h)=(h−1)c(g)
`
in characteristic two. Thus V embeds as the principal cocycles W, W/V is trivial, and W^G=0: a G-fixed c takes values in V^G=0. Hence W is nonsplit and its unique minimal nonzero submodule is V. In W⋊G, W is again the 2-core. A linear normalizer of G on W preserves V; its restriction to V already induces an inner automorphism of G, since G=GL(V). After correcting by that inner map, it centralizes G and is the identity on V and the one-dimensional quotient. Its difference from identity would land in V^G, hence is zero. The normalizer is exactly G.

Every cocycle into W projects trivially to W/V because G is perfect, so is a cocycle into V. All such cocycles become principal in W: the displayed identity says that evaluation of any c∈W is the principal W-cocycle from c, under the identification of V with its principal cocycles. Thus W⋊G is complete. It is directly indecomposable since W has a unique minimal submodule and the action is faithful. The numerical check is small and reconstructs from the two generators, requiring consistency on every directed Cayley edge:
```js
const I=[1,2,4],A=[2,4,1],B=[1,3,4];
const act=(g,x)=>g.reduce((v,t,i)=>v^(((x>>i)&1)?t:0),0);
let count=0;
for(let a=0;a<8;a++)for(let b=0;b<8;b++){
  const Q=[[I,0]],m=new Map([[I.join(),0]]);let ok=true;
  for(let i=0;i<Q.length&&ok;i++){
    const [g,x]=Q[i];
    for(const [h,y] of [[A,a],[B,b]]){
      const k=h.map(t=>act(g,t)),z=x^act(g,y),s=k.join();
      if(m.has(s)){if(m.get(s)!==z){ok=false;break;}}
      else {m.set(s,z);Q.push([k,z]);}
    }
  }
  if(ok){if(Q.length!==168)throw Error("not all of GL(3,2)");count++;}
}
if(count!==16)throw Error("cocycle count");
```

## The repeated two-mark block

AGL(2,2)=S4, so the two copies interchange at the next step. In S4 wr C2 the characteristic 2-core is the base V4² (the linear quotient S3 wr C2 has trivial 2-core). The linear complement has characteristic normal C3², distinguished as its 3-core. That group has precisely the two distinct irreducible two-dimensional constituents on the translation space, with different kernels. Its normalizer must permute those constituents and so lies in GL(2,2) wr C2, exactly the complement. Restricting a cocycle to C3² and averaging (its order is odd) allows killing the restriction by a principal cocycle. Thereafter the cocycle takes values in the C3²-fixed vectors, which are zero. Hence the wreath product is complete. No statement about solvability of the halting problem is involved.