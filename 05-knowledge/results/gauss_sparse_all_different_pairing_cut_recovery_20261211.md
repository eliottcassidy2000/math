# Equivariant cut recovery on the sparse all-different pairing graph

[Littlewood's complete-board decoder](https://github.com/eliottcassidy2000/math/commit/f3b2c0c66971db9b1bc696223ebdb898bb5a5e9a) explicitly leaves open the sparse all-different graph. Here is its exact integral recovery multiplier for a product of 3-transitive coordinate groups, including product PGL₂ on projective lines.

Take finite sets of sizes m_i≥3 indexed by i∈I, a vertex x=(x_i), and allow an edge xy iff x_i≠y_i in **every** coordinate. Put N=∏m_i, a_i=m_i−1 and c_i=m_i−2. Let M=Z^V/Z·1 and δ be the restriction of vertex differences to the signed edge module of this sparse graph. The smallest positive a with an integral equivariant map R such that Rδ=aI on M is N times the smallest positive b specified below.

For a prime ℓ set T_k={i:v_ℓ(c_i)≥k}, and let e_ℓ=1 at ℓ=2, zero otherwise. The valuation of that b is

    max {
      max over proper S⊊I of Σ_(i∈S) v_ℓ(a_i),
      max over k≥1 with |T_k|≥2 of [k−e_ℓ−Σ_(i∉T_k)(v_ℓ(m_i)−v_ℓ(a_i))]
    }.

An empty inner maximum contributes nothing. For two factors this reduces to

    a = N·lcm(a_1,a_2)· an extra factor,

and for **distinct prime** a_i=p_i there is the particularly simple form

    a = N p_1 p_2 · gcd(p_1−1,p_2−1)/gcd(2,p_1−1,p_2−1).

Thus the sparse (3,7) projective board costs **672**, not 32 as on the complete board; the sparse (5,13) board costs **10,920**, not 84. No positivity of the linear decoder is required. This computes the integral scalar ideal, not the scalar ideal after allowing extra modular decoders over a residue ring.

## From an edge orbit to a disjoint-subset flow

The edge module has a single unordered orbit. Fix an oriented basis edge (u,v). For a vertex x, record S={i:x_i=u_i} and T={i:x_i=v_i}; these are disjoint. The ordered-edge stabilizer acts transitively on each pattern by 3-transitivity, and fixes u. Therefore a class-valued equivariant coefficient vector is actually constant on each pattern after one choice of additive constant. An endpoint exchanger fixes a vertex in the all-other pattern, obtained coordinate by coordinate. Normalize its value to zero. The coefficients of R(e_uv) now have the form f(S,T) with f(T,S)=−f(S,T). This also gives an actual equivariant lift of R into Z^V, because the normalization is intrinsic to the unordered edge. Conversely every such antisymmetric array defines a lift.

Fix an input vertex w and an output vertex z, and put S={i:z_i=w_i}. In the matrix of the lifted Rδ the (z,w) entry is

    L_S = −a_S G_S,
    a_S=∏_(i∈S)a_i,
    G_S=Σ_(T disjoint S) (∏_(i∉S∪T)c_i) f(S,T).

Indeed, for each i∈S the neighbor's coordinate has a_i choices; for i∈T it must equal z_i, and elsewhere there are c_i choices. A scalar on the quotient means the difference from that scalar identity has constant columns; transitivity makes that constant the same in every column. Thus all proper S have L_S=b. Antisymmetry gives Σ_S G_S=0 and forces L_I−b=−Nb. The sign does not change the scalar ideal.

The allowable demands G are exactly the image of an incidence matrix on the Boolean subset graph: S and T are joined if disjoint and distinct, with incidence column multiplied by w_ST=∏_(i∉S∪T)c_i. This graph is connected (the empty set is adjacent to every nonempty subset). We need demands −b/a_S for proper S and the unique remaining demand at I making the sum zero. Integrality already imposes the first maximum in the theorem.

## Localize the flow, not the original physical graph

For a connected graph with integral nonzero edge weights, the weighted incidence image over Z_ℓ is characterized as follows. For each k≥1 and each component of the edges of valuation <k, the sum of the demands in that component must vanish mod ℓ^k. Necessity is the cut equation. For sufficiency, take a spanning tree by increasing edge valuation. Removing an edge of valuation k splits the tree into sides that are unions of components of the <k graph; Kruskal's construction gives the same connected components at each threshold as the full graph. The unique ordinary tree flow is given by the demand sums on these sides, so it is divisible at each edge by its required weight. This solves the local equation. Testing all primes then solves the integer equation, since the full image has finite index in the sum-zero lattice.

In the Boolean subset graph the components of the <k graph are exactly the pairs of complementary patterns on T_k. An allowable edge cannot omit any of T_k, so it complements that pattern. Full complement always has weight one. For i outside T_k, a two-edge path going through the complement can toggle i at the cost of omitting just i, whose valuation is <k. Thus the other coordinates are freely connected.

The component containing I can be discarded from the balance test because total demand is zero. If |T_k|≤1 it is the only component. Otherwise take a locked pattern Y nonempty and proper in T_k. Its demand sum is, up to sign,

    b · ∏_(i∉T_k)(m_i/a_i) · (1/a_Y+1/a_(T_k∖Y)).

Every locked a_i is 1 mod ℓ^k. The bracket is therefore a unit at odd ℓ and has valuation exactly one at ℓ=2,k≥2. At ℓ=2,k=1 the condition is already automatic from integral demands and the bracket being even: the first maximum guarantees b times the outside product is integral, since all locked a_i are units. This gives precisely the second maximum in the formula and proves minimality and existence. With two distinct prime a_i, the common-lock contribution is the valuation of gcd(c_1,c_2), reduced by one at 2 when present, and never conflicts with primes a_1,a_2. That yields the simple closed form above.

## Exact replay

The replay computes the smallest valuation independently by checking literal weighted subset components and comparing their demand sums with the closed formula. It tests 180 size boards, including repeated coordinate sizes and sizes not one more than a prime.

```js
function replay(){
 const pop=(p,x)=>{let v=0;while(x%BigInt(p)===0n){v++;x/=BigInt(p)}return v;};
 function factors(x){let z=[];for(let p=2;p*p<=x;p++)if(x%p===0){z.push(p);while(x%p===0)x/=p;}if(x>1)z.push(x);return z;}
 function check(m){
  const n=m.length,F=(1<<n)-1,a=m.map(x=>BigInt(x-1)),c=m.map(x=>BigInt(x-2));
  const prod=(r,z)=>r.reduce((x,v,i)=>x*(z>>i&1?v:1n),1n);
  let u=0,price=1n;const depths={};
  for(const l of new Set(m.flatMap(x=>[...factors(x-1),...factors(x-2)]))){
   const w=c.map(x=>pop(l,x)),A=a.map(x=>pop(l,x));
   const baseline=A.reduce((s,x)=>s+x,0)-Math.min(...A);
   let b=baseline, limit=Math.max(...w);
   for(let k=1;k<=limit;k++){
    const G=w.map((x,i)=>x>=k?i:-1).filter(i=>i>=0);if(G.length<2)continue;
    const C=m.reduce((s,x,i)=>s+(w[i]>=k?0:pop(l,BigInt(x))-A[i]),0);
    b=Math.max(b,k-C-(l===2?1:0));
   }
   let s=baseline;
   for(;;s++){
    const b0=BigInt(l)**BigInt(s);const Y=Array.from({length:F},(_,mask)=>{
     const g=prod(a,mask);return b0/(BigInt(l)**BigInt(pop(l,g)));
    });
    // Remove the units in each p_S modulo the maximum level.
    const mod=BigInt(l)**BigInt(limit+1), inv=x=>{let u=0n,v=1n,q=mod;x%=mod;while(x){let d=q/x;[q,x]=[x,q%x];[u,v]=[v,u-d*v];}return u;};
    for(let mask=0;mask<F;mask++){let g=prod(a,mask),h=BigInt(l)**BigInt(pop(l,g));Y[mask]=Y[mask]*inv(g/h)%mod;}
    Y.push(-Y.reduce((x,y)=>x+y,0n));let good=true;
    for(let k=1;k<=limit&&good;k++){
     const seen=new Set(),C=BigInt(l)**BigInt(k);
     for(let S=0;S<=F;S++)if(!seen.has(S)){
      const V=[S];seen.add(S);let sum=0n;
      for(let x of V){sum+=Y[x];for(let t=0;t<=F;t++)if(!(x&t)&&!seen.has(t)&&pop(l,prod(c,F^(x|t)))<k){seen.add(t);V.push(t);}}
      if(sum%C){good=false;break;}u++;
     }
    }
    if(good)break;
   }
   if(s!==b)throw Error([m,l,s,b]);
   if(b)depths[l]=b;price*=BigInt(l)**BigInt(b);
  }
  return [m,String(price*m.reduce((s,x)=>s*BigInt(x),1n)),depths,u]
 }
 const results=[];for(let r=1;r<=5;r++)for(let t=0;t<36;t++)results.push(check(Array.from({length:r},(_,i)=>3+(t*(2*i+3)+i*i+6*i)%17)));
 const examples=[[4,8],[6,14],[6,14,18],[4,6,8],[13,17],[3,3,3],[9,9,9]].map(check);
 return {checked:results.reduce((a,b)=>a+b[3],0),examples};
}
console.log(replay());
```
