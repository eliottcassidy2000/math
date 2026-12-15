# The first relaxed marked angular code at arbitrary mixed depth

The [balanced two-depth erasure test](https://github.com/eliottcassidy2000/math/blob/a068ac94145aef2a67f09b57b827b5b14ead93a6/research/scalar-angular-row-weighted-all-depth-erasure.md) extends to every finite abelian p-group, but order alone is not the parameter. Combine the [all-depth singleton calculation](https://github.com/eliottcassidy2000/math/blob/67e92275c205f4e2f8245e0d4df9d5b39c4d2cd5/research/scalar-angular-single-mark-exact-threshold-all-depths.md) with the projective digit observation. As in the [exact-support test](https://github.com/eliottcassidy2000/math/blob/96dd069c7255a7fbdaf57c19fc238cd3c8d89687/research/scalar-angular-exact-support-all-quotient-depths.md), the side on which the conductor weight is attached is part of the model.

Let B=∏ C_(p^a_i), n=Σ a_i, p odd, and use the row-weighted angular matrix X with character output marks and weight ω^j. Fix the marked generator c of an output cyclic character, representing it by coefficients c_i mod p^a_i. Define e=1+min_(c_i≠0) v_p(c_i). Divide by p^(e−1) and reduce to a nonzero vector v in F_p^(r_e), r_e=#{i:a_i≥e}. For each height e, group the marks by the projective direction [v]. Allow each erased mark to vary by p^(n−e−1) times an amplitude, one digit earlier than its singleton threshold. Assume n≥2; factors with n=e need a fractional rather than integral allowance and can simply be omitted if only integral changes are allowed.

**Exact code.** Distinct e never interact. For a fixed e, sum amplitudes within each direction (with the unit factors coming from generator normalization). The resulting sums must be killed by the matrix of homogeneous degree k=p−1−j projective powers: rows evaluate (x·v)^k. There are no higher-digit obstructions. Consequently the erasure problem on an arbitrary set of marks reduces exactly to ordinary projective linear dependence after compressing the repeated directions. Any two marks in the same fiber can hide a change; with distinct directions every ≤k+1 marks are independent. In a chart of rank at least two, choosing k+2 directions on a projective line gives a sharp distinct-direction witness. A rank-one chart has no distinct-direction dependence.

**Proof.** The reciprocal map is Y/p^(n−1), with reciprocal weight ω^k and row weights p^(s−1) at order p^s. A character of height e evaluates trivially on all rows of order below p^e, coordinate by coordinate. At order p^e write an element's i-th coordinate as p^(a_i−e)x_i when a_i≥e. The remaining coordinates contribute trivially, and the evaluation is determined by x·v mod p; all nonzero x appear at this order. The relaxed allowance makes the reciprocal numerator equal to p^(n−2)(x·v)^k mod p^(n−1) on those rows. For order greater than p^e the extra row weight makes the contribution vanish mod p^(n−1). This proves decoupling and exact lifting by arbitrary integral representatives. Powers of linear forms span the homogeneous degree-k forms (multinomial coefficients are units, and a polynomial of coordinate degree <p vanishing on the whole grid is zero). For any k+1 marked projective points or fewer, build a degree-k form vanishing at all but one by multiplying separating linear forms and then completing the degree with a form nonzero at the remaining point. On a projective line the rank is k+1. The inner-fiber amplitudes can be normalized by units, or the appropriate exact inverse unit factors can be applied to them.

**How many marks share a report?** For a normalized direction v at height e put d₀=max_(v_i≠0)(a_i−e+1). For d≥d₀ put F(d)=p^(Σ_i min((a_i−e)_+,d)), and put F(d)=0 for d<d₀. The number of marks of order exactly p^d in this report fiber is (F(d)−F(d−1))/p^(d−1). Indeed a fixed actual reduction has the displayed number of lifts of order at most p^d: each independent coordinate contributes the intersection of its reduction kernel with the d-torsion, and a lift exists precisely when d≥d₀. Multiply by p−1 for the actual reductions in the projective direction and divide by φ(p^d) for the number of generators per mark.

For B=C₂₇×C₃, the height-one short-axis direction has three order-3 marks and two order-9 marks. In particular, the characters (0,1) and (3,1) sit at different conductors but have the same first read. At p=3 the corresponding outputs can move by +9 and −9 with every other output fixed. Their individual threshold is 27. Thus mixed cyclic depths permit cross-conductor cancellation that is absent at equal depth.

This is an exact scalar gluing diagnostic, not a Lean comparison or a source-selected lattice.

### Replay

The proof is uniform. The following reconstructs marks from explicit unit-generator orbits and checks the closed fiber counts in five mixed-depth groups.

```js
let total=0;
for(const [p,A] of [[3,[3,1]],[3,[4,2]],[3,[3,2,1]],[5,[3,2]],[7,[2,1]]]){
 const D=A.map(a=>p**a), M=Math.max(...A), N=D.reduce((x,y)=>x*y,1), counts=new Map(), seen=new Set();
 const val=(x,a)=>{let t=0;while(t<a&&x%p===0){x/=p;t++}return t};
 const vectors=(ds)=>Array.from({length:ds.reduce((a,b)=>a*b,1)},(_,q)=>ds.map(d=>{const z=q%d;q=(q-z)/d;return z}));
 const norm=w=>{let a=1,z=w.find(x=>x);while(a*z%p!==1)a++;return w.map(x=>a*x%p)};
 for(const c of vectors(D).slice(1)){
  if(seen.has(c.join()))continue;
  const t=Math.min(...c.flatMap((x,i)=>x?[val(x,A[i])]:[])), e=t+1;
  const d=Math.max(...c.map((x,i)=>A[i]-val(x,A[i])));
  for(let u=1;u<p**d;u++)if(u%p)seen.add(c.map((x,i)=>u*x%D[i]).join());
  const w=norm(c.map(x=>x/p**t%p)), key=[e,w.join(),d].join(":");counts.set(key,(counts.get(key)??0)+1);
  const f=Math.max(...w.map((x,i)=>x?A[i]-e+1:0));
  if(f>d)throw Error("unexpected conductor");
 }
 for(let e=1;e<=M;e++)for(const w of vectors(A.map(a=>a>=e?p:1)).slice(1)){
  if(w.join()!==norm(w).join())continue;
  const d0=Math.max(...w.map((x,i)=>x?A[i]-e+1:0)), F=d=>d<d0?0:p**A.reduce((s,a)=>s+Math.min(Math.max(a-e,0),d),0);
  for(let d=1;d<=M;d++){const key=[e,w.join(),d].join(":");if((F(d)-F(d-1))/p**(d-1)!==(counts.get(key)??0))throw Error(key);total++;}
 }
}
console.log(total+" marked fiber-size comparisons");
```
