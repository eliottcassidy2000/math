# Sharp erasures in the elliptic-quadric norm pencil

**PROVED, all finite fields.** Let K=F_(q⁴), E=F_(q²), and N be the relative norm K→E. Label projective points of K over F_q by [N(v)] in E^×/F_q^× (q+1 labels). Fix P=[1], a point of the elliptic quadric D of label [1]. For each of the q²+q+1 projective lines through P, keep its vector of counts by label. These are the usable orbit profiles in the [elliptic-quadric denominator construction](https://github.com/eliottcassidy2000/math/commit/f613d70a350bd3a21edb51ba8d9a0cc5cca6e3f2).

Any **q erasures** from this pencil leave full profile rank modulo p, for q a power of p. The smallest erasures that lose rank have size **q+1**, and are exactly:

- odd characteristic: all q+1 pencil lines in the tangent plane to D at P, the only bad deletion of this size;
- characteristic two: all q+1 pencil lines in any one of the q+1 planes through the E-spread line of P.

Each listed deletion loses exactly one rank, not more. In even characteristic, only the tangent-plane deletion already blocks the specific target indicator of label [1] modulo 2; the others lose an orbit channel but not that target modulo 2. No integral lift for those rank-deficient deletions is inferred from the last assertion.

This is robustness of the **orbit-profile construction**. It is not the effect of deleting directions from D itself. In particular, after any q profile erasures the remaining orbit averages still give the q-denominator cell certificate of the concurrent all-field result.

## 1. Exact polynomial for evaluating any profile functional

Work over F_q, which does not change the ranks of the integer profile matrix modulo p. A functional on the q+1 norm labels has a unique expression

    ψ([y]) = c + F(y),

where F is homogeneous of degree d=q−1 in the two F_q coordinates of E. Evaluation of F is independent of the representative; these q dimensions inject on the projective line and sum to zero there. Indeed, on finite affine representatives the degree-d coefficient is the only contributor to the sum; the missing point at infinity cancels it. The constant has sum q+1=1 in F_q, supplying the remaining dimension.

For v∉F_q, the line with vector span ⟨1,v⟩ has points [1+t v] for t∈F_q and [v]. The functional on its orbit profile is

    c − H(v),   H(v) = [t^d] F(N(1+t v)).

The polynomial in t has degree at most 2d. Its t^(2d) term cancels the infinity contribution when summing over t; only positive multiples of d have nonzero power sums. The coefficient H has homogeneous degree d in the four coordinates of v. For v on the F_q-line of 1, H=0: the coefficient is λ^d F(1) binom(2d,d) if v=λ, and that binomial is divisible by p by Lucas.

The map F↦H is injective in every characteristic. Over an algebraic closure, separability splits the norm into two products. With independent split coordinates a,b,u,v the norm polynomial is ((1+a t)(1+b t),(1+u t)(1+v t)). Setting b=v=0 makes its coefficient of t^d exactly F(a,u). Thus no nonzero functional has identically zero profile polynomial c−H (the constant is detected at the origin).

## 2. Sharp support of a nonzero profile functional

By the [generalized Reed–Muller minimum-weight theorem, Leducq Theorem 1](https://arxiv.org/pdf/1001.2554#page=2), a nonzero polynomial function of degree ≤q−1 in four coordinates has support of size at least q³. The equality supports are affine hyperplanes. Each nonzero pencil-line profile value accounts for exactly q(q−1) vectors outside the F_q-line of 1 (all its spanning vectors v not on that line), and the base line contributes at most q vectors. If s profiles are nonzero, then

    q³ ≤ q(q−1)s+q,

so s≥q+1. This proves the resilience bound. At equality necessarily c≠0, the base line is in the support, and the support is a linear hyperplane ℓ=0 containing 1. The polynomial is then c(1−ℓ^d), by the same minimum-word description, or by factoring its vanishings on the q−1 parallel affine hyperplanes ℓ=b≠0. Thus H=cℓ^d.

## 3. Classify every equality hyperplane

In the split coordinates write ℓ=Aa+Bb+Cu+Dv. All four coefficients are nonzero if ℓ≠0: Frobenius cyclically permutes the four embeddings, so a zero coefficient would force all four zero. Restrict H=cℓ^d first to (a,u), then to (b,u). Both restrictions of H are the same polynomial F evaluated at the two remaining variables. Comparing the coefficient of a u^(d−1) in the first and b u^(d−1) in the second gives A=B (d is a unit). Likewise C=D. Consequently ℓ=λ∘B₁ for an F_q-linear nonzero functional λ on E and B₁(v)=v+v^(q²). One can see the descent directly: ℓ kills ker(B₁), hence factors through the surjective F_q-linear relative trace. The same restriction to (a,u) forces F=cλ^d as a polynomial on E.

If p is odd, ℓ(1)=2λ(1)=0 forces λ(1)=0. Conversely for that one projective choice of λ, the constant term of λ(N(1+t v)) vanishes, so its d-th power has coefficient ℓ(v)^d at t^d. This is exactly the tangent plane of the trace-norm quadric at P.

If p=2, ℓ(1)=0 for **every** λ. In a polynomial (A₀+A₁t+A₂t²)^d, a contribution to t^d using s>0 quadratic terms would use s constant terms as well. That multinomial coefficient vanishes mod 2, because those two copies of s add with a binary carry. Thus the t^d coefficient is just A₁^d. This proves that all q+1 choices of λ work; their kernels are the planes containing ker(B₁)=E. In either characteristic the minimum functional for a fixed such plane is unique up to a scalar, by polynomial injectivity and the minimum-word description. Hence removing its q+1 lines gives exactly a one-dimensional annihilator.

The obstructing functional is ψ([y])=c(1+λ(y)^d). For odd p the only bad plane has λ(1)=0, giving ψ([1])=c. For even p the value at [1] is c exactly for the one λ with λ(1)=0, and is zero for every other minimum erasure. This proves the claimed distinction between full profile rank and the specific target.

## Sources and exact replay

This adds erasure information to [Euler's even-field proof](https://github.com/eliottcassidy2000/math/commit/f613d70a350bd3a21edb51ba8d9a0cc5cca6e3f2), the parallel all-characteristic polynomial proof, and [Hadamard's odd-field interpolation](https://github.com/eliottcassidy2000/math/commit/2817865114775304958533b76ab0ad11d2ac9802). I revisited the [July covering-reach packet](https://github.com/eliottcassidy2000/math/commit/0f27d604eb98341f3398f7e39be4514e221e0164), which retains finite marked incidence instead of extrapolating a covered fraction. Here the absolute count is a minimum-weight bound on a functional, and the actual planes require the equality case rather than a dimension estimate. Leducq's primary proof uses parallel restrictions and their degree losses; the application here is to a degree-(q−1) polynomial in the four vector coordinates, not to a generic line bank.

The replay independently builds F_(q⁴), the norm labels and the entire pencil for q=2,3,4,5,7. It tests every through-P plane (129 total, with exactly 3,1,5,1,1 bad planes respectively) and checks the loss is one in each bad plane. The theorem also rules out all non-planar erasure sets of the same size; that inference is from the proof, not the replay.

```js
function test(p,n,q){
 const Q=p**n, mod=x=>(x%p+p)%p;
 const digs=(x,k)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p);
 function irre(f){
  for(let d=1;d<=n/2;d++)for(let a=0;a<p**d;a++){
   const g=[...digs(a,d),1],b=f.slice();
   for(let i=n;i>=d;i--)if(b[i]){const v=b[i];for(let j=0;j<=d;j++)b[i-d+j]=mod(b[i-d+j]-v*g[j]);}
   if(b.every(x=>x===0))return false;
  }
  return true;
 }
 let f;for(let i=1;i<Q;i++){const g=[...digs(i,n),1];if(g[0]&&irre(g)){f=g;break;}}
 if(!f)throw Error('field');
 const ds=Array.from({length:Q},(_,x)=>digs(x,n)),enc=v=>v.reduce((s,x,i)=>s+x*p**i,0);
 const add=(a,b)=>enc(ds[a].map((x,i)=>(x+ds[b][i])%p));
 function mul(a,b){
  const u=ds[a],v=ds[b],z=new Int32Array(2*n-1);
  for(let i=0;i<n;i++)if(u[i])for(let j=0;j<n;j++)z[i+j]+=u[i]*v[j];
  for(let j=2*n-2;j>=n;j--){const y=mod(z[j]);if(y)for(let i=0;i<n;i++)z[j-n+i]-=y*f[i];}
  return enc(Array.from(z.slice(0,n),mod));
 }
 function pow(a,j){let v=1;for(;j;j>>=1,a=mul(a,a))if(j&1)v=mul(v,a);return v;}
 const base=[],profileLabel=new Uint32Array(Q),Tr=new Uint32Array(Q), lab=new Map();
 for(let x=0;x<Q;x++){
  const y=pow(x,q),z=pow(y,q),w=pow(z,q);if(y===x)base.push(x);Tr[x]=add(add(x,y),add(z,w));
  if(x){const h=pow(mul(x,z),q-1);if(!lab.has(h))lab.set(h,lab.size);profileLabel[x]=lab.get(h);}
 }
 if(base.length!==q||lab.size!==q+1)throw Error('norm classes');
 const P=[],seen=new Set(base);
 for(let v=0;v<Q;v++)if(!seen.has(v)){
  const r=new Int32Array(q+1);r[profileLabel[1]]++;
  for(const t of base)r[profileLabel[add(v,t)]]++;
  P.push([v,r]);
  for(const a of base)if(a)for(const t of base)seen.add(add(mul(a,v),t));
 }
 function rank(rows){
  const piv=[];let r=0;
  for(let v of rows){v=Array.from(v,mod);for(let j=0;j<=q;j++)if(v[j]){
   if(piv[j]){const a=v[j];v=v.map((x,i)=>mod(x-a*piv[j][i]));}
   else {let u=1;while(u*v[j]%p!==1)u++;piv[j]=v.map(x=>x*u%p);r++;break;}
  }}
  return r;
 }
 let drops=0,profileFailures=[];const used=new Set();
 for(let a=1;a<Q;a++)if(Tr[a]===0&&!used.has(a)){
  for(const u of base)if(u)used.add(mul(a,u));
  const r=rank(P.filter(([v])=>Tr[mul(a,v)]!==0).map(([,v])=>v));
  if(r===q){drops++;profileFailures.push(a)}else if(r!==q+1)throw Error('rank after erasure');
 }
 if(P.length!==q*q+q+1||rank(P.map(([,v])=>v))!==q+1||drops!==(p===2?q+1:1))throw Error('totals');
 return {q,lines:P.length,badPlanes:drops};
}
console.log([[2,4,2],[3,4,3],[2,8,4],[5,4,5],[7,4,7]].map(a=>test(...a)));
```
