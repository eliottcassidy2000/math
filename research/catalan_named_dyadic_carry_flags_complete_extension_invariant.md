# Named dyadic carry flags classify the marked quota extension

[The even-port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-even-modulus-odd-cycle-gluing.md) keeps the lost division by two as a seam. [Shannon's multi-quota result](https://github.com/eliottcassidy2000/math/commit/88c14d97c3f1e74d23014e5f3b62d68b2b3caff9) assigns a rank to each depth, recovering the unmarked Smith groups. Retaining *which* binary combinations survive each depth gives a complete invariant of the extension with named odd chords, even when all unmarked Smith counts agree.

Let H be the finitely generated quotient quota group and V=F₂^o the space on the named odd chords. In the presentation E=(Z^o⊕H)/⟨2e_j+a_j⟩, fix the quotient identification E/H=V. Isomorphism of marked extensions permits any automorphism of H and requires the identity on V; it does not fix a choice of lift e_j. Let W=H/2H, let A:V→W send each basis vector to a_j mod 2, and set
```
F_e = (2H+H[2^(e−1)])/2H  in W,
K_e = A^(-1)(F_e)         in V.       (e≥1)
```
Here H[2^t] is the subgroup killed by 2^t. The dimensions of K_e are o−r_e in the existing rank formula.

**Exact marked theorem.** A named parity word v admits some lift of order dividing 2^e precisely when v∈K_e. For fixed H and V, two extensions are isomorphic with the stated markings if and only if all their actual subspaces K_e coincide, not merely their dimensions. The theorem includes free quota factors.

## Proof

A lift of v is z=Σ_j v_j e_j+h with binary representatives v_j and h∈H. Hence 2^e z=−2^(e−1)Σ_j v_j a_j+2^e h. It can vanish precisely when Σ_j v_j a_j is in 2H+H[2^(e−1)]. This proves the interpretation and necessity.

First, the reduction of Aut(H) on W is exactly the full stabilizer of the ascending flag F_e. In Smith coordinates list the finite dyadic exponent blocks in increasing order, followed by the free block. The F_e are initial sums of finite blocks; the odd torsion vanishes in W. Modulo 2, one can map a generator of a larger cyclic factor or a free factor into a smaller one by any coefficient, while a map from smaller to larger has even coefficient. All flag-preserving matrices are realized by the diagonal block general linear groups and elementary shears from higher to lower blocks. Diagonal matrices over F₂ lift to invertible matrices over the relevant 2-power cyclic ring; on the free block use integer elementary transvections and permutations. A shear is an actual automorphism since its off-block part squares to zero. Extend independently by the identity on the odd torsion.

If A and A' produce the same named flag K_e, then K_1=ker A=ker A'. The linear map A v↦A' v is well-defined on im A and identifies its intersections with each F_e. Extend bases adapted to these intersections to bases of W respecting the full flag, also including the final free layer. This gives an automorphism of W stabilizing the flag and carrying A to A'. Lift it to an automorphism φ of H by the preceding paragraph. For each named chord φ(a_j)−a'_j is in 2H; choose h_j with 2h_j=−(φ(a_j)−a'_j). The map h↦φ(h), e_j↦e'_j+h_j respects 2e_j+a_j=0 and induces an isomorphism both on the kernel H and on the quotient V, hence on E. This proves sufficiency. If one instead fixes H pointwise, then the stricter invariant is A itself, not just the flag.

**How many markings can one Smith table hide?** For fixed dimensions, the allowable nested flags K_e are exactly those with each jump no larger than the corresponding Smith layer; append the full V after the last finite layer, with jump bounded by the free rank. Any such flag is realized by mapping vectors in a basis for each jump to independent coordinates of that Smith layer, and killing a basis for K_1. Thus the count is the Gaussian multinomial for these flag dimensions, with no additional extension choices up to the stated equivalence.

## The smallest two-layer example

Take H=C₂⊕C₄ and two named chords. Map them to the two indicated generators, and then interchange their assignments. Both unmarked groups are C₄⊕C₈; all state counts agree. But K₂ is the line of the first named chord in one chart and the second in the other. There is a third marking in which K₂ is their sum. Thus only one of three named nonzero parity words can have an order-four lift, and the Smith counts cannot say which. Two triangles and two isolated quota controls realize these maps exactly: put each mark on a triangle root and use the isolated quotas to impose the two cyclic orders.

These are even-modulus algebraic chart invariants, not results about the odd physical Catalan loss, the numerical value of every marked optimum, or unrestricted Erdős #600. For finite H the same argument with 2 replaced by a prime p gives the corresponding mod-p flag for uniform relations p e_j+a_j. With free integral factors at odd p, the extension criterion still uses the image of Aut(H), but the flag alone may fail: H=Z, p=5, one named chord, and marks 1 and 2 have the same flag but no integral automorphism of H changes one into the other modulo 5.

## Replay
For H=C₂⊕C₄⊕C₈ and three named chords, checks 16,384 torsion-lift decisions and compares all 512 extension maps with their explicit flag-stabilizer orbits (106 classes).
```js
const sizes=[2,4,8],V=8,slots=[0,1,2],got=new Map(),seen=new Map();
let checks=0;
for(let word=0;word<512;word++){
 let cols=slots.map(i=>(word>>(3*i))&7);
 const img=v=>slots.reduce((z,i)=>z^((v>>i&1)?cols[i]:0),0);
 let flag=[];
 for(let e=1;e<=4;e++){
  let bits=0;
  for(let v=0;v<V;v++){
   const predicted=(img(v)>>Math.min(3,e-1))===0;
   const exact=sizes.every((m,j)=>{
    const a=slots.reduce((z,i)=>z+((v>>i&1)&&(cols[i]>>j&1)?1:0),0);
    for(let u=0;u<m;u++)if((2**e*u-2**(e-1)*a)%m===0)return true;
    return false;
   });
   if(predicted!==exact)throw Error('torsion lift');
   if(exact)bits|=1<<v;
   checks++;
  }
  flag.push(bits);
 }
 let run=Infinity;
 for(let bits=0;bits<8;bits++){
  const T=x=>x ^ (((bits&1)&&(x&2)?1:0)^((bits&2)&&(x&4)?1:0)^((bits&4)&&(x&4)?2:0));
  run=Math.min(run,cols.reduce((z,x,i)=>z+(T(x)<<(3*i)),0));
 }
 const k=flag.join(':');
 if(got.has(k)&&got.get(k)!==run||seen.has(run)&&seen.get(run)!==k)throw Error('orbit flag');
 got.set(k,run);seen.set(run,k);
}
console.log({checks,orbits:got.size});
```
