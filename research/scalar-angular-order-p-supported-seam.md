# Exact angular lattice supported on the order-p marks

This continues [Euler's full three-band law](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md) but asks a different question: which output changes can be confined to the order-p rows, with all the higher-order outputs *literally unchanged*? This is a local scalar model for the [integral diagonal gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/README.md#reconstruction-gates), not a projective Lean lift.

Let B=∏ C_(p^a_i), r be the number of coordinates, n=Σa_i, p odd, and η=ω^j nontrivial. The angular matrix X has character rows and element columns. Let Λ=im X over Z_p, E the coordinate submodule of the order-p rows, X₀ the elementary angular matrix with the same weight for B/pB, and Y₀ the reciprocal elementary matrix (so Y₀X₀=p^(r−1)I). For a marked projective direction v in B/pB put d(v)=max{a_i:v_i≠0}. In the natural order-p output coordinates the intersection is exactly

    Λ ∩ E = X₀ diag_v(p^(n−d(v)−r+1)) Z_p^P.

This is not the image of the reduction of the full matrix. It is the integral kernel of observing every higher-order output, written in the remaining coordinates.

**Proof.** By [reciprocal angular duality](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md), a vector z supported on E lies in Λ iff the reciprocal matrix Y sends z into p^(n−1) times the full input lattice. For a row of Y whose element has order p^e and reduction v≠0, its evaluation against these order-p characters is precisely p^(e−1)(Y₀z)_v, up to a Teichmüller unit from the generator. Elements reducing to zero contribute no constraint. Among all lifts of v, the least possible e is d(v): a unit coordinate of length a_i forces e≥a_i, and setting every zero coordinate to literal zero attains the maximum over the remaining coordinates. Consequently the entire test reduces to (Y₀z)_v in p^(n−d(v))Z_p, with no further conditions. Inverting Y₀ gives the formula; its displayed exponents are nonnegative since n−max a_i≥r−1. In particular the direction of the shortest effective lift, not just the raw count of retained marks, controls the additional divisibility.

**Rank-two Smith law for the isolated layer.** Write a≥b and list exponents relative to the full order-p coordinate lattice Z_p^(p+1). If a=b, they are b−1 with multiplicity j+1 and b with multiplicity p−j. If a>b, they are b−1 with multiplicity j+1, b with multiplicity p−j−1, and a once. In fact the formula is p^(b−1)X₀ with one short-axis column scaled by p^(a−b). After factoring out p^(b−1), deleting that column modulo p still leaves rank j+1: evaluation of a degree-j homogeneous binary form at any j+1 distinct projective points is injective. The determinant valuation is p−j+a−b. The largest exponent is a−b+1, read from the inverse diag(…,p^(b−a),…)Y₀/p, whose marked short-axis row has a unit before division. Subtracting the largest exponent leaves exactly one per other nonzero exponent. For example, p=3, (a,b)=(4,2), j=1 gives (1,1,2,4). When b≥2 every change with that support vanishes on the first digit, although the unrestricted order-p outputs have mod-p rank j+1.

**Reconstruction use.** Do not replace an exact support constraint by quotienting the ambient matrix modulo p: the two operations produce different observable lattices. A candidate comparison section using this angular model can use the displayed inverse test on the surviving layer. This proves no identification with a named absolute-shtuka object or Lean proof interface.

## Exact replay of the constraint reduction

The replay enumerates every nonzero reduction vector's least lift order in four mixed-depth groups and compares the complete row constraint against the projectively reduced row test on 400 exact vectors. The proof, not the sample, establishes the theorem.

```js
const assert=t=>{if(!t)throw Error("mismatch")};
const mod=(x,q)=>(x%q+q)%q;
const pow=(x,k,q)=>{let y=1n;for(;k;k>>=1n,x=x*x%q)if(k&1n)y=y*x%q;return y};
let trials=0;
for(const [p,A,j] of [[3,[2,2],1],[3,[4,2],1],[3,[3,2,1],1],[5,[3,2],2]]){
 const P=BigInt(p), n=A.reduce((a,b)=>a+b), Q=P**BigInt(n-1), D=A.map(a=>p**a), N=p**n;
 const project=v=>{const u=v.find(x=>x%p);if(u===undefined)return null;let b=1;while((b*u)%p!==1)b++;return v.map(x=>x*b%p)};
 const marks=new Map();
 for(let i=1;i<N;i++){
  let q=i;const v=D.map(d=>{const x=q%d;q=Math.floor(q/d);return x}), z=project(v);if(!z)continue;
  let d=0;for(let k=0;k<A.length;k++){let h=A[k],s=v[k];while(h&&s%p===0){s/=p;h--}d=Math.max(d,h);}
  const key=v.map(x=>x%p).join();if(!marks.has(key)||marks.get(key).d>d)marks.set(key,{d,z});
 }
 const u=Array.from(new Map([...marks.values()].map(o=>[o.z.join(),o.z])).values());
 const chi=x=>x?pow(BigInt(x),BigInt(p-1-j)*P**BigInt(n),Q):0n;
 const dot=(v,w)=>v.reduce((s,x,i)=>s+x*w[i],0)%p;
 const m=v=>Math.max(...A.filter((_,i)=>v[i]));
 for(const [_,{d,z}] of marks)assert(d===m(z));
 let state=17n;
 for(let t=0;t<100;t++){
  const z=u.map((_,i)=>{state=(48271n*state)%2147483647n;return mod(state,Q)});
  // Include exact positive cases alongside generic negatives.
  if(t%3===0)z.fill(0n);
  if(t%3===1)for(let i=0;i<z.length;i++)z[i]=Q/P*(z[i]%P);
  const check=(v,d)=>mod(u.reduce((s,w,i)=>s+chi(dot(v,w))*z[i],0n),P**BigInt(n-d))===0n;
  assert([...marks.values()].every(o=>check(o.z,o.d))===u.every(v=>check(v,m(v))));
  trials++;
 }
}
console.log(trials+" exact vector comparisons, with all nonzero reduction vectors enumerated");
```
