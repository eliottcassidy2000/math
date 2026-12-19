# Original measured block sums: the exact cost of removing a seam

December 19, 2026. Sources: [original M87874, lines 75–89](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M87874.lean#L75-L89), declaration `w004905`; [reading edition, lines 80–99](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/R/RelativeSizeCalculusDimension.lean#L80-L99), declaration `rel_blockSum`. Both prove additivity on **already split** objects. The proof uses the product-meet identity, inserts a two-step inclusion chain, then identifies its two terms via the coordinate-projection image/preimage adjunction. The companion `w462199` and `w751202` are the nested dimension-difference and map-plus-kernel distance results. Their [previous overlap extraction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7e1a3537b24e76aaafba3b48cc400692dfc1a789/research/heraclitus-original-measured-map-exact-overlap-defect.md) identifies the one missing intersection quantity. This note derives a new optimization statement **in the ordinary finite-dimensional vector-space model**, not a Lean build or an abstract descent theorem.

## Exact optimum, including equality cases

Fix two named blocks X,Y and a subspace A ≤ X⊕Y. Let P_X,P_Y be the projections and C_X=A∩X, C_Y=A∩Y (identify each coordinate space with its embedded copy). Set H=P_X⊕P_Y and C=C_X⊕C_Y, the smallest split hull and largest split core. Use δ(A,B)=dim A+dim B−2 dim(A∩B). Then the minimum distance to any split subspace is exactly

    c = dim H − dim A = dim A − dim C.

There is more than just the hull and the core. The linear relation A induces a canonical isomorphism P_X/C_X ≅ P_Y/C_Y: for x choose y with (x,y) in A and take its class; changes are exactly C_Y, with kernel C_X. Identify both quotients with Q. Then dim Q=c and A/C is the diagonal. **Every optimal split** is given by one subspace S≤Q: take the inverse images of the same S on both blocks. Over F_q the number is the sum of Gaussian binomial coefficients [c choose j]_q for 0≤j≤c. These optima are ordered by inclusion exactly as the subspaces of Q.

Here is a full-distance version. For any split B, put B₀=(B∩H)+C. Intersecting B with H keeps A∩B unchanged and raises the distance back to B by precisely dim B−dim(B∩H). Adding C increases both dim B and dim(A∩B) by dim C−dim(C∩B), so that number is also the exact cost of omitting C. Finally B₀/C = U⊕V with U,V≤Q and its intersection with A/C is the diagonal of U∩V. Thus

    δ(A,B) = c + δ_Q(U,V)
                + dim B−dim(B∩H) + dim C−dim(C∩B).

All three additional terms are nonnegative. This proves the minimum, necessity of C≤B≤H, and the complete list of equality cases.

## Tie to the preceding map defect

Use T=proj_Y and compare A with the pure receiving port B=P_Y embedded as 0⊕P_Y. Both images equal P_Y but T(A∩B)=C_Y. Hence the previous image-intersection defect ρ for this pair is exactly c. In particular, the same integer measures the false overlap of this receiving-port comparison and the least edit to an actually split object. Comparing projected sizes of two independent blocks, as permitted by the original additive theorem, does not decide whether the preimage had this seam. This is a two-port vector-space calculation, not a claim about general valued modules, Frobenius, or a global shtuka.

In F₂³⊕F₂³ the seam sizes 0,1,2,3 occur on respectively 256, 1225, 1176, 168 subspaces; the respective numbers of optimal repairs are 1,2,5,16. Exact enumeration of all 2,825 subspaces against the 256 split ones (723,200 distances):

```js
function lattice(n) {
  const levels=Array.from({length:n+1},()=>new Set());levels[0].add(1n);
  for(let d=0;d<n;d++) for(const A of levels[d]) {
    const a=Array.from({length:1<<n},(_,i)=>i).filter(i=>A>>BigInt(i)&1n);
    for(let v=1;v<1<<n;v++) if(!(A>>BigInt(v)&1n)) {
      let B=A;for(const u of a)B|=1n<<BigInt(v^u);levels[d+1].add(B);
    }
  }
  return levels.flatMap((S,d)=>[...S].map(A=>[A,d]));
}
function rank(A){let t=0;for(;A;A&=A-1n)t++;return Math.log2(t);}
const small=lattice(3), full=lattice(6), block=[];
for(const [U,u] of small)for(const [V,v] of small){
  let B=0n;for(let i=0;i<8;i++)if(U>>BigInt(i)&1n)for(let j=0;j<8;j++)if(V>>BigInt(j)&1n)B|=1n<<BigInt(i+8*j);
  block.push([B,u+v]);
}
const tally={};
for(const [A,a] of full){
  let X=0n,Y=0n;
  for(let t=0;t<64;t++)if(A>>BigInt(t)&1n){X|=1n<<BigInt(t&7);Y|=1n<<BigInt(t>>3);}
  const c=rank(X)+rank(Y)-a;
  let best=Infinity,count=0;
  for(const [B,b] of block){const d=a+b-2*rank(A&B);if(d<best){best=d;count=0;}if(d===best)count++;}
  if(best!==c||count!==[1,2,5,16][c])throw Error('mismatch');
  tally[c]=(tally[c]??0)+1;
}
console.log({spaces:full.length,products:block.length,pairs:full.length*block.length,tally});
```
