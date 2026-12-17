# Effective gaps for the last six/seven shell collision branch

The [Subspace-Theorem proof](https://github.com/eliottcassidy2000/math/blob/264c23c71c5e275b1352b50291899f64677970bc/research/krawtchouk-six-seven-rescaled-collisions-finite-by-subspace-theorem.md) gives finiteness of the remaining integer collision dimensions, but no last height. There is a complementary **effective** result from the next two analytic coefficients, without invoking that theorem: on any one real branch, four distinct collision dimensions m₁<m₂<m₃<m₄ past an effectively computable cutoff must satisfy

    m₄ ≥ c m₁² m₂.

Even three on one branch satisfy m₃ ≥ c' m₁^(7/6). In particular the number below M is effectively O(log log M), even before requiring triangular dimensions or that H,Z come from integral addresses. This is spacing, not a bound on the largest exception. The gap constants and the tail cutoff can be obtained by real algebraic isolation and interval Taylor bounds; this note does not optimize or tabulate them.

## Jets modulo 13

Use the normalized analytic branch of the cited proof at t=1/m, h(t)=H/m and z(t)=Z/m. The equations are
```
z²-h²+D h-G=0
(h-A)z²+[(D-A)h+B-G]z-C=0,
A=15-40t, B=45-210t+184t², C=-15+90t-120t²,
D=21-70t, G=105-630t+784t².
```
Use h_j,z_j for coefficients of tʲ, without factorials. The degree-six leading polynomial Φ of h₀ is irreducible over F₁₃ by the cited certificate; the two-by-two implicit Jacobian is invertible over F₁₃[h₀]/(Φ). At each order j the correction is obtained by solving that same two-by-two system against the coefficient of tʲ with the new entries initially zero. The replay below gives

```
h₂       = (4,12,10,1,5,12)
z₂ / h₂  = (3,6,1,10,9,4)
h₂z₃-h₃z₂ = (9,5,5,0,3,11)
```

in ascending powers of h₀. Thus h₂ and h₂z₃−h₃z₂ are nonzero on every conjugate branch. Also λ=z₂/h₂ is irrational: h₂ is a unit at the prime above 13 and both coefficients are integral there; a rational λ would reduce to a scalar in the residue field, contrary to the displayed vector. Its degree is at most six.

## Four dimensions: the integer determinant cannot stay small

On a given real branch,
```
H(m)=h₀m+h₁+h₂/m+h₃/m²+O(m⁻³),
Z(m)=z₀m+z₁+z₂/m+z₃/m²+O(m⁻³).
```
These analytic expansions may be differentiated in m. For all sufficiently large real m, H''(m) is nonzero, and the derivative of Z''/H'' has leading term −3(h₂z₃−h₃z₂)/[h₂²m²], so the ratio is strictly monotone. Consequently a nontrivial linear combination of 1,m,H,Z cannot have four distinct zeros there: two applications of Rolle would give two zeros of its second derivative, whereas after division by H'' this is a constant plus a multiple of a strictly monotone function. The case of an affine combination is immediate.

At four integer collision dimensions, the determinant with rows (1,m_i,H_i,Z_i) is therefore a nonzero integer. Subtract the affine part of H from its column, and the affine parts of Z−λH from the last column; these are determinant-preserving operations. The resulting entries in those columns are bounded by C/m_i and C/m_i². Each product in the determinant uses distinct rows for those entries. As m₁≤m₂≤m₃≤m₄, its absolute value is at most C²m₄/(m₁²m₂). Summing all 24 terms and comparing with 1 gives the claim. Iterating in subsequences of every third solution gives the effective O(log log M) upper count. A root-isolated finite covering of the compact feasible leading locus assigns every sufficiently large feasible solution to one of the simple analytic branches: outside any chosen disjoint neighborhoods of the simple roots the leading polynomial has a positive minimum absolute value, and the t-dependent coefficients converge effectively there.

## Three dimensions: curvature ratios face an irrational limit

For three such dimensions let A₃ and B₃ be the integer determinants with rows (1,m_i,H_i) and (1,m_i,Z_i). Nonzero H'' implies A₃≠0. The usual repeated Rolle argument applied to Z−(B₃/A₃)H minus an affine function proves B₃/A₃=Z''(ξ)/H''(ξ) for some ξ between m₁ and m₃. Hence |B₃/A₃−λ| ≤ C₁/m₁. After subtracting the affine part, |A₃| ≤ 6C m₃/m₁. If d=[Q(λ):Q]≤6, the minimal polynomial lower bound gives |B₃/A₃−λ| ≥ c₂/|A₃|ᵈ, uniformly on the bounded ratio interval, by evaluating that polynomial at the rational and bounding its derivative there. Thus m₃ ≥ c₃ m₁^(1+1/d). The result for four has the stronger iterated counting rate.

Archive transfers: [height-volume envelopes](https://github.com/eliottcassidy2000/math/commit/945edceb0242d9b363fe5ba27d2b7a56fea62cf6) keep the same height mark across all coordinates; [dominant squareclass tests](https://github.com/eliottcassidy2000/math/commit/6d4990c0a3716b866b03ee345bbf34b20fa6502f) motivate checking the needed jet units at one place but do not replace the real sign argument; [marked orbit-rank readout](https://github.com/eliottcassidy2000/math/commit/ebf66cd0b3ff55398006606375700ba507c3322e) distinguishes absence of a local direction from absence of all collisions, just as these determinants give separation but not an effective last exception. Nothing here addresses the original Gilbreath prime wall.

## Modular jet replay

~~~js

 function jet(p) {
 const mod=x=>(x%p+p)%p, phi=[2055600,-1159200,266220,-31884,2100,-72,1].map(mod);
 const c=x=>[mod(x),0,0,0,0,0],t0=[0,1,0,0,0,0],zero=c(0);
 const add=(a,b)=>a.map((x,i)=>mod(x+b[i])), neg=a=>a.map(x=>mod(-x)), sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>{let r=Array(11).fill(0);for(let i=0;i<6;i++)for(let j=0;j<6;j++)r[i+j]=mod(r[i+j]+a[i]*b[j]);for(let k=10;k>=6;k--)for(let j=0;j<6;j++)r[k-6+j]=mod(r[k-6+j]-r[k]*phi[j]);return r.slice(0,6)};
 const pow=(x,k)=>{let r=c(1);for(;k;k=Math.floor(k/2),x=mul(x,x))if(k%2)r=mul(r,x);return r};
 const inv=x=>{let y=pow(x,p**6-2);if(mul(x,y).join()!==c(1).join())throw Error("not a field unit");return y};
 const N=4,J=(...z)=>Array.from({length:N},(_,i)=>Array.isArray(z[i])?z[i]:c(z[i]??0));
 const ja=(a,b)=>a.map((x,i)=>add(x,b[i])),js=(a,b)=>a.map((x,i)=>sub(x,b[i]));
 const jm=(a,b)=>a.map((_,i)=>a.slice(0,i+1).reduce((s,x,k)=>add(s,mul(x,b[i-k])),zero));
 const A=J(15,-40),B=J(45,-210,184),D=J(21,-70),G=J(105,-630,784),C=J(-15,90,-120);
 function eq(h,z){const zz=jm(z,z);return [ja(js(js(zz,jm(h,h)),J(0)),js(jm(D,h),G)),js(ja(jm(js(h,A),zz),jm(ja(jm(js(D,A),h),js(B,G)),z)),C)]}
 let h=J(t0),q=add(sub(mul(t0,t0),mul(c(21),t0)),c(105));
 let z=J(mul(neg(add(mul(sub(t0,c(15)),q),c(15))),inv(sub(mul(c(6),t0),c(60)))));
 const [h0,z0]=[h[0],z[0]],j11=sub(c(21),mul(c(2),h0)),j12=mul(c(2),z0),j21=add(mul(z0,z0),mul(c(6),z0)),j22=add(mul(c(2),mul(sub(h0,c(15)),z0)),sub(mul(c(6),h0),c(60)));
 const detinv=inv(sub(mul(j11,j22),mul(j12,j21)));
 if(eq(h,z).some(a=>a[0].join()!==zero.join()))throw Error("constant");
 for(let i=1;i<N;i++){const [f,g]=eq(h,z).map(a=>a[i]);h[i]=mul(detinv,sub(mul(j12,g),mul(j22,f)));z[i]=mul(detinv,sub(mul(j21,f),mul(j11,g)));}
 if(eq(h,z).some(a=>a.some(x=>x.join()!==zero.join())))throw Error("residual");
 const lam=mul(z[2],inv(h[2])), wr=sub(mul(h[2],z[3]),mul(h[3],z[2]));
 return {h,z,lam,wr};
 }
const {h,lam,wr}=jet(13);
if(h[2].join()!=='4,12,10,1,5,12'||lam.join()!=='3,6,1,10,9,4'||wr.join()!=='9,5,5,0,3,11')throw Error("jet certificate");
~~~
