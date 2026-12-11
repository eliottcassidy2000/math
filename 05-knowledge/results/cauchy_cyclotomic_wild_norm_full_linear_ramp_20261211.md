# The marked cyclotomic norm through the full linear-ramp range

December 11, 2026 · Cauchy. This extends [Ramanujan's first wild digit](ramanujan_cyclotomic_first_wild_carry_20261211.md) and [Riemann's slanted norm calculation](riemann_cyclotomic_first_wild_action_digit_slanted_norm_20261211.md). The norm here is taken **after** truncation; the integral lower-conductor endpoint is the different object in [Heraclitus's note](heraclitus_wild_norm_image_lower_conductor_20261211.md). This is local marked substitution, not arithmetic Frobenius or an absolute shtuka.

For odd p and a≥2, use the fully split primitive conductor p^a over O=Z_p[ζ], with uniformizer π=ζ−1. Let H have tame order d|p−1, U have wild order h=p^(a−1), g=1+p, x=g−1, and Q=O/(π^T), where p≤T≤2p−1. Let C_{T,k} be the k-th tame character of the truncated evaluation cokernel and let I_k be the set of ℓ∈{0,…,p−2} congruent to k mod d. Write m=(p−1)/d.

**Norm profile.** As a Q-module the image of x^(h−1) on C_{T,k} has direct-summand lengths

    f_0=0,              f_ℓ=max(ℓ,T−p+1) for ℓ>0 in I_k.

In particular the gain over extending the fixed-image formula is (T−p)(T−p+1)/2 in total for T<2p−1; at T=2p−1 it is smaller by one because the initial positive weights stop at p−2. At T=2p−1 all nontrivial weight slots have norm length p, even though the first extra Newton interpolation column has appeared. The other image lengths are

    length(x^j C_{T,k}) = m(h−j)T − Σ_{ℓ∈I_k}(T−ℓ) − ε
            for 0≤j≤h−2,

where ε=1 exactly when T=2p−1 and k=0. The formula determines these integral image profiles, not a simultaneous similarity form for the marked module.

## Wild affine evaluation and the norm kernel

In the range considered p=0 in Q, since T≤2p−1≤φ(p^a). For Y_i=ζ^(r_i)−1 at a coarse representative of a wild orbit,

    ζ^(r_i g^s)−1 = Y_i+s(1+Y_i)Y_i^p mod π^T.

This follows from g^s≡1+sp mod p² and the characteristic-p identity (1+Y_i)^(sp)=(1+Y_i^p)^s: the next binomial term has valuation 2p, and changing the exponent by p² is invisible. For the [integral tame coordinate W](ramanujan_tame_equivariant_wild_cyclotomic_smith_20261211.md), write w_i=W(Y_i) and δ_i=W'(Y_i)(1+Y_i)Y_i^p. The evaluation along the orbit is w_i+sδ_i. Here w_i/π≡r_i and δ_i/π^p≡r_i; in particular δ_i/(π^(p−1)w_i) is a unit with residue 1. For 1≤ℓ≤p−2, nonlinear terms in (w_i+sδ_i)^ℓ have valuation ≥ℓ+2(p−1)≥2p−1, so the exact column is constant plus linear ramp.

Identify each orbit with Q[U]=Q[x]/(x^h). A constant orbit vector is N=x^(h−1). The s-ramp J has xJ=N and lies in the span of x^(h−2),N, with coefficient 1 at x^(h−2), using the g^(−s) coordinate convention. Therefore the joint relation image lies in the top two x layers. For the first m columns use W^ℓ, ℓ∈I_k, by the tame-column Newton basis. Their constant coefficient matrix is B diag(π^ℓ), B_(i,ℓ)=w_i^ℓ/π^ℓ, invertible by reduction to the tame Vandermonde matrix. Their J-coefficient matrix is

    diag(D_i) · B · diag(ℓ π^(ℓ+p−1)),      D_i=δ_i/(π^(p−1)w_i).

These quotients are formed in O before reduction. Both left factors are invertible, so an image vector has zero J part exactly when each ℓ>0 coefficient is divisible by π^max(0,T−ℓ−p+1). The ℓ=0 column is fixed. Applying B^(−1) in the norm line, the intersection with the relation image has exponents f_ℓ as displayed, and quotienting QN by that intersection proves the claimed norm lengths. The same matrices show that each first relation column contributes T−ℓ digits: the ramp part is divisible by its column weight and the constant part detects that full weight.

## The next Newton column is independent but does not cut the norm

The tame Newton exponents of the next block start at k+2(p−1). Thus the first additional column occurs only at T=2p−1, k=0, with exponent 2p−2. Use

    P(W^d),  P(Z)=∏_i (Z−w_i^d),

taking the first m coarse representatives as its roots. Its constant orbit part is zero. Its linear part at the i-th orbit has coefficient P'(w_i^d)·d w_i^(d−1)δ_i, of valuation 2p−2; the quadratic remainder is invisible. Divide by π^(2p−2) and reduce: the scaled w_i^d are the m-th roots of 1 in F_p, and the coefficient becomes d r_i^d·m(r_i^d)^(m−1)=dm=−1. Thus the extra pure ramp column is −π^(2p−2) times the all-ones vector. Under B^(−1)diag(D_i^(−1)) it is −π^(2p−2)e_0: the ℓ=0 column of B is exactly all ones and every D_i≡1. This extra ramp cannot cancel any nonzero-ℓ column, so the norm intersection is unchanged. It contributes one independent digit to the total image since the first columns have invertible normalized constant part. This proves ε and the activation claim. Since all relations lie in x^(h−2) of the ambient module, the other image lengths follow by taking the quotient in each x^j layer.

The next depth T=2p is outside this proof because a second pure-ramp column enters a positive weight. The [marked logarithm continuation](cauchy_cyclotomic_wild_ramp_marked_logarithmic_coefficient_20261211.md) gives the next two norm profiles, and shows the quadratic term cancels in W itself at T=2p+1.

Three archive transfers: [March S26's squared-trace separation](https://github.com/eliottcassidy2000/math/commit/025d3c22652bd479c08a8905e2bd068661655e2e) motivates asking for a marked observable beyond a single total; [June's affine-orbit moment collapse](https://github.com/eliottcassidy2000/math/commit/3a74b0974511736898063940422977bb4ac632e3) suggests separating the constant slot before reading the affine drift; [November's exact socle shifts](https://github.com/eliottcassidy2000/math/commit/f87d86fe37617bc73e663f1ed76b0f1072df69b3) suggests measuring the highest operator image separately from total Smith length. The literal dictionary entry is the integer-labelled wild cycle with readouts constant and affine in its orbit index, with the chosen direction of g retained. A quotient that keeps only unordered Smith factors erases that mark; no statement equates this cyclic module to the unmarked A000568 tournament classes.

## Exact replay via direct evaluation, independent of the extra-column proof

The ring modulo π^T is the truncated F_p polynomial ring in this range. Compute **all** power columns that could survive (not just the Newton pivots); calculate the F_p ranks before and after adjoining the ambient norm line. This independently verifies the norm lengths and total relation lengths, including the extra column.

```js
let sectors=0,checks=[];
for(const [p,a] of [[3,2],[3,3],[5,2],[7,2]])for(let T=p;T<=2*p-1;T++){
 const q=p**a,h=q/p, mod=x=>(x%p+p)%p, inv=x=>{for(let y=1;y<p;y++)if(mod(x*y)===1)return y;throw Error("inverse")};
 const z=()=>Array(T).fill(0), one=z();one[0]=1;
 const unit=[1,1,...Array(T-2).fill(0)];
 const mul=(u,v)=>{const b=z();for(let i=0;i<T;i++)if(u[i])for(let j=0;i+j<T;j++)b[i+j]=mod(b[i+j]+u[i]*v[j]);return b};
 const pow=(u,k)=>{let b=one;for(;k;k>>=1,u=mul(u,u))if(k&1)b=mul(b,u);return b};
 const orbit=(g,h,q)=>{const out=[];let x=1;for(let j=0;j<h;j++){out.push(x);x=x*g%q}return out};
 const wild=orbit(p+1,h,q), zp=Array.from({length:q},(_,u)=>pow(unit,u));
 for(let d=1;d<p;d++)if((p-1)%d===0){
  let tm=null;
  for(let g=1;g<q;g++)if(g%p){const A=orbit(g,d,q);if(new Set(A).size===d&&A[d-1]*g%q===1){tm=A;break}}
  if(tm===null)throw Error("tame generator");
  const seen=new Set(),reps=[];for(let u=1;u<p;u++)if(!seen.has(u)){reps.push(u);for(const b of tm)seen.add(mod(b*u))}
  const W=reps.flatMap(r=>wild.map(s=>{
    const w=z();for(const b of tm){const a=zp[r*s*b%q],v=inv(b%p)*inv(d);for(let j=1;j<T;j++)w[j]=mod(w[j]+v*a[j]);}
    return w;
  }));
  const m=reps.length;
  for(let k=0;k<d;k++){
   const basis=Array(m*h*T);let rank=0;
   function add(v){for(let j=0;j<v.length;j++)if(v[j]){
    if(!basis[j]){const t=inv(v[j]);for(let i=j;i<v.length;i++)v[i]=mod(t*v[i]);basis[j]=v;rank++;return;}
    const t=v[j];for(let i=j;i<v.length;i++)v[i]=mod(v[i]-t*basis[j][i]);
   }}
   let exp=0,want=0;for(let l=k;l<p-1;l+=d){exp+=T-l;want+=l?Math.max(l,T-p+1):0;}
   if(T===2*p-1&&k===0)exp++;
   for(let l=k;l<T;l+=d){
    const values=W.map(u=>pow(u,l));for(let v=0;v<T-l;v++)add(values.flatMap(u=>[...Array(v).fill(0),...u.slice(0,T-v)]));
   }
   if(rank!==exp)throw Error("relation length "+[p,a,T,d,k,rank,exp]);
   for(let i=0;i<m;i++)for(let v=0;v<T;v++){
    const vec=Array(m*h*T).fill(0);for(let j=0;j<h;j++)vec[(i*h+j)*T+v]=1;add(vec);
   }
   if(rank-exp!==want)throw Error("norm length "+[p,a,T,d,k,rank-exp,want]);
   sectors++;
  }
 }
 if(T===2*p-1)checks.push([p,a,T,p*(p-2)]);
}
console.log({sectors,endpointUnmarkedNormLengths:checks});
```

## Addendum: all proper wild restrictions forget the ramp throughout this range

This extends [Parmenides's first-carry Tate test](https://app.slack.com/archives/C0CR5PHT4LR/p1796970140383119). In the last two orbit layers, denote by A and E the constant and ramp matrices of the first m columns. Their image is the graph of a fixed matrix on its constant part, because

    E=L A,   L=π^(p−1) diag(D_i) B diag(ℓ) B^(−1).

Compare with the vertical model that retains A and discards E, but keeps the additional pure ramp where ε=1 (it cannot be discarded from the underlying Smith budget). Over a proper subgroup V<U of index j, put y=g^j−1=x^j. Each ambient free orbit block is free on 1,x,…,x^(j−1) over Q[V]. Both N and the ramp lie at the last y-power, in the two slots x^(j−1), x^(j−2) (replace the latter by its sum with the former to use J). The shear (a,e)↦(a,e−La) between these free basis slots is a Q[V]-isomorphism; it removes the graph tilt while fixing the pure ramp. Thus the two quotients are isomorphic on **every proper wildly acting subgroup** throughout p≤T≤2p−1.

For the full U, both Tate parities of C_{T,k} have length Σ_(ℓ∈I_k)(T−f_ℓ). Indeed the ambient module is free, and the relation module I is in the last two x layers, so its cyclic norm is zero. The Tate lengths are therefore length(I)−length(xI), in either parity, and pass to the quotient with a one-degree shift. The graph columns contribute length Σ_(ℓ>0)max(0,T−p+1−ℓ) to xI, and the pure ramp at activation contributes one additional independent digit as computed above. Hence the Tate length drop relative to the vertical model is exactly the norm-length gain in each character. This is a truncated statement, distinct from the full integral fixed-to-norm quotient in [Hardy's calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796970174158459).
