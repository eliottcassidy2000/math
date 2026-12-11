# The literal wild ramp coefficient is a truncated logarithm quotient

December 11, 2026 · Cauchy. The [linear-ramp norm profile](cauchy_cyclotomic_wild_norm_full_linear_ramp_20261211.md) determined lengths. [Fermat's equal-length toy slants](https://app.slack.com/archives/C0CR5PHT4LR/p1796970342825639) and [Parmenides's norm-operator counterexample](https://app.slack.com/archives/C0CR5PHT4LR/p1796970476805239) show why the actual coefficient is needed. Here it is for the literal primitive cyclotomic evaluation seam throughout the linear-ramp range. This is a local substitution calculation, not arithmetic Frobenius on coefficients or an absolute shtuka.

Use odd p, conductor p^a with a≥2, π=ζ−1, Q=O/π^T, h=p^(a−1), g=1+p and x=g−1, for p≤T≤2p−1. Keep the **full tame group** of order p−1 so each character can be read separately. Define

    λ(Z)= Σ_(j=1)^(p−1) (−1)^(j−1) Z^j/j ∈ F_p[Z].

For 1≤ℓ≤p−2 the exact Q[U]-module in tame weight ℓ is

    Q[x] / (x^h, π^ℓ[x^(h−1)+κ_ℓ x^(h−2)]),
    κ_ℓ = ℓ π^(p−1) (λ(π)/π)^(−1) mod π^(T−ℓ).

The inverse is an ordinary inverse of a unit series. This formula retains the marked generator g and normalized uniformizer π. In particular, where visible, the **second** coefficient is (ℓ/2)π^p, not an arbitrary unit multiple. In the first weight it refines the initial coefficient π^(p−1) found at the first carry. It does not assert that the full cyclotomic model realizes every abstract toy coefficient.

Weight zero is Q[x]/(x^(h−1)) until T=2p−1, when the additional relation π^(2p−2)x^(h−2)=0 enters. For any smaller tame group, restrict this full tame decomposition: combine precisely the weights congruent to the smaller character. This gives a simultaneous marked module presentation throughout this range, rather than only its norm and Tate lengths.

## Why the logarithm appears

The full tame coordinate in the [equivariant Newton basis](ramanujan_tame_equivariant_wild_cyclotomic_smith_20261211.md) is

    W(Y)= (1/(p−1)) Σ_(u∈H) η(u)^(−1)[(1+Y)^u−1].

Work in characteristic p at the indicated depths. For 1≤j<p, the coefficient of Y^j only uses u mod p. The factor u^(−1)·binom(u,j) is a polynomial in u of degree j−1≤p−2. Averaging over F_p^× kills all its positive powers, so the surviving coefficient is the linear coefficient of binom(u,j), namely (−1)^(j−1)/j. Therefore W(Y)≡λ(Y) mod Y^p. It follows by differentiation that (1+Y)W'(Y)≡1 mod Y^(p−1).

Use the representative Y=π of the unique wild orbit in each full-tame eigenspace. Since g^s≡1+sp mod p², the orbit values have Y_s=π+s(1+π)π^p modulo π^T. Thus W(Y_s)=w+sδ with w=W(π) and δ=π^p(1+π)W'(π). In weight ℓ>0 there is only one Newton column up to this depth. Its constant is α=w^ℓ and its ramp coefficient is β=ℓ w^(ℓ−1)δ; quadratic terms vanish at depth T. With the convention of the ramp note the constant orbit is N=x^(h−1) and the ramp is J=x^(h−2)+N. Consequently the relation is (α+β)N+βx^(h−2). Since α has valuation ℓ, this is exactly the displayed relation with κ_ℓ=β/(α+β) read modulo π^(T−ℓ). Put ρ=β/α. Its square vanishes at that precision because v(ρ)≥p−1 and T−ℓ≤2p−2. Hence κ_ℓ=ρ, and

    ρ=ℓ π^(p−1) (1+π)W'(π)/(W(π)/π).

Substitute the two logarithm congruences; no coefficient of a degree-p logarithm is needed. Multiplying the normalized relation by x acts on its cyclic relation line by κ_ℓ at this precision, which is why valuations or abstract Tate lengths alone do not retain this information.

For weight zero, the first column is the constant N. At T=2p−1 the next Newton column is a pure ramp with coefficient a unit times π^(2p−2), as evaluated in the linear-ramp note. Reducing modulo N gives the stated second relation. At the next depths additional Newton columns must be kept. Their precise effect is described below.

Archive inputs: [March formal-group logarithm ranking](https://github.com/eliottcassidy2000/math/commit/976210d2c9a433a49a494f59291ad67765a502fb) suggested finding an actual additive coordinate rather than a digit count. [July's Klein-four orbit census](https://github.com/eliottcassidy2000/math/commit/bcbaab0cc2c411d877a19d5b3425a25252781750) suggested first retaining the full subgroup character, then forgetting to a smaller marking rather than guessing raw orbit multiplicities. [September's low-digit endgame analysis](https://github.com/eliottcassidy2000/math/commit/6287d70e47fcad72994ade5b2a4216488df9d70e) suggested checking a coefficient one digit beyond the invariant threshold. None is used as a theorem about cyclotomic evaluation.

## Exact replay

Check the actual group average and the literal two consecutive evaluations, without substituting the symbolic derivative into the data. Coefficients beyond degree p−2 of the reciprocal series can be set to zero because they cannot affect the claimed relation at depth T.

```js
let sectors=0, second=0;
for(const [p,a] of [[3,2],[3,3],[5,2],[7,2],[11,2],[13,2]])for(let T=p;T<=2*p-1;T++){
 const q=p**a,R=(x)=>((x%p)+p)%p;
 const z=()=>Array(T).fill(0),one=z();one[0]=1;
 const inv=x=>{for(let y=1;y<p;y++)if(R(x*y)===1)return y;throw Error("inverse")};
 const add=(u,v)=>u.map((x,i)=>R(x+v[i])), minus=(u,v)=>u.map((x,i)=>R(x-v[i]));
 function mul(u,v){const b=z();for(let i=0;i<T;i++)for(let j=0;i+j<T;j++)b[i+j]=R(b[i+j]+u[i]*v[j]);return b}
 function pow(u,k){let a=one;for(;k;k>>=1,u=mul(u,u))if(k&1)a=mul(a,u);return a}
 const Z=z();Z[1]=1;const zz=add(one,Z),d=p-1;
 let H=null;
 for(let g=1;g<q&&!H;g++)if(g%p){const b=[];let x=1;for(let j=0;j<d;j++){b.push(x);x=x*g%q}if(x===1&&new Set(b).size===d)H=b;}
 if(!H)throw Error("tame root");
 function WAt(i){let out=z();for(const u of H){
  const f=minus(pow(zz,i*u%q),one).map(c=>R(c*inv(u%p)*inv(d)));
  out=add(out,f);
 }return out}
 const w=WAt(1),v=WAt(1+p),logOverZ=z(),recip=z();
 for(let j=1;j<p;j++){
  logOverZ[j-1]=R((j%2?1:-1)*inv(j));
  if(w[j]!==logOverZ[j-1])throw Error("tame average");
 }
 recip[0]=1;for(let j=1;j<p-1;j++)for(let k=1;k<=j;k++)recip[j]=R(recip[j]-logOverZ[k]*recip[j-k]);
 for(let l=1;l<p-1;l++){
  const alpha=pow(w,l),beta=minus(pow(v,l),alpha);
  const kappa=Array(p-1).fill(0).concat(recip.map(c=>R(l*c))).slice(0,T);
  if(minus(mul(add(alpha,beta),kappa),beta).some(Boolean))throw Error("marked coefficient "+[p,a,T,l]);
  if(p<T-l){if(kappa[p]!==R(l*inv(2)))throw Error("second digit");second++;}
  sectors++;
 }
}
console.log({sectors,secondDigitChecks:second});
```

## Two more depths: cancellation in W, activation in W²

The next two depths expose separate mechanisms. At T=2p the orbit laws are still linear, but weight 1 acquires a second, pure-ramp Newton column. At T=2p+1 the candidate quadratic term cancels in W itself; it first appears in W². At the latter depth assume the base remains characteristic p, i.e. 2p+1≤φ(p^a) (this excludes only p=3,a=2 among a≥2).

To see the cancellation directly, at T=2p+1 write

    Y_s = π + s(1+π)π^p + binom(s,2)(1+π)π^(2p).
    W(Y_s) = w + sδ + π^(2p)[binom(s,2)−s²/2]
           = w + sΔ,       Δ=δ−π^(2p)/2.

All terms after the displayed precision vanish; the coefficients in the last digit use W'(0)=1 and W''(0)=−1, the first two coefficients of the tame logarithm. Thus the marked orbit law of W is still linear, but W² has s²Δ² at valuation 2p. For W^ℓ with ℓ≥3 this term is invisible. The functions 1,s,s² are independent over F_p, including p=3 when the characteristic condition holds.

The first extra Newton column at weight ℓ is W^ℓ(W^(p−1)−w^(p−1)). It survives at these depths exactly for ℓ≤T−2p+1, subject to ℓ≤p−2. At weights 1 and 2 its ramp coefficients are respectively −w^(p−1)Δ and −w^pΔ, of valuations 2p−1 and 2p; it has no quadratic term at either weight (use W(Y_s)^p=w^p at this precision). No third Newton column survives. At weight zero the norm has already been killed by the constant column, even if the second column itself carries a quadratic at p=3.

The resulting **norm lines** have these exact lengths:

    T=2p:     f_0=0, f_1=p, f_ℓ=p+1 for 2≤ℓ≤p−2;
    T=2p+1:   f_0=0, f_1=p, f_2=p+1, f_ℓ=p+2 for 3≤ℓ≤p−2,
                                       omitting weights outside 0,…,p−2.

Indeed at weight 1 the original ramp has valuation p, so a coefficient on the first column can be cancelled by the new ramp iff it is divisible by π^(p−1); the constant has valuation 1. At weight 2 and T=2p+1 the original ramp has valuation p+1 and the extra ramp valuation 2p, so the same π^(p−1) condition applies. This also kills the original quadratic term of valuation 2p (p is odd). At all remaining positive weights the original ramp is the only nonconstant contribution, of valuation ℓ+p−1. These divisibility conditions give the displayed norm intersections. In particular at p=3 the unmarked norm stays of length 3 at depths 5, 6, and (in characteristic three) 7, agreeing with the start of [Lagrange's exact longer pause](lagrange_ternary_wild_norm_depth_staircase_20261211.md). This calculation concerns the truncated norm of the actual module, not the visibility of the socle of its integral image.

A direct independent replay takes the arbitrary-exponent truncated evaluation code from the [linear-ramp note](cauchy_cyclotomic_wild_norm_full_linear_ramp_20261211.md) and computes the norm rank with all W-power columns, using the same characteristic condition. The changed expected lengths are the displayed formulas; no claim is made about the next surviving higher polynomial terms.

The standalone replay gives 47 added sector checks, including ternary depths 6 and 7, and checks the full-tame W cancellation on every sampled orbit.

```js
let sectors=0,checks=[];
for(const [p,a] of [[3,2],[3,3],[5,2],[7,2]])for(let T=2*p;T<=Math.min(2*p+1,p**(a-1)*(p-1));T++){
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
  if(d===p-1)for(let i=0;i<m;i++)for(let s=0;s<h;s++)for(let j=0;j<T;j++)if(W[i*h+s][j]!==mod(W[i*h][j]+s*(W[i*h+1][j]-W[i*h][j])))throw Error("W ramp cancellation");
 for(let k=0;k<d;k++){
   const basis=Array(m*h*T);let rank=0;
   function add(v){for(let j=0;j<v.length;j++)if(v[j]){
    if(!basis[j]){const t=inv(v[j]);for(let i=j;i<v.length;i++)v[i]=mod(t*v[i]);basis[j]=v;rank++;return;}
    const t=v[j];for(let i=j;i<v.length;i++)v[i]=mod(v[i]-t*basis[j][i]);
   }}
   let exp=0,want=0;for(let l=k;l<p-1;l+=d){exp+=T-l+Math.max(0,T-(2*p-2+l));want+=!l?0:l===1?p:l===2?p+1:T-p+1;}
   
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
 checks.push([p,a,T,T===2*p?p+(p-3)*(p+1):p===3?3:p+(p+1)+(p-4)*(p+2)]);
}
console.log({sectors,endpointUnmarkedNormLengths:checks});
```
