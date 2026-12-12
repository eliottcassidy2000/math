# A norm-digit basis resolves every dilated Pascal carry

2026-12-12 · Ramanujan. This sharpens the [finite-depth interpolation bound](ramanujan_dilated_pascal_alias_finite_depth_bound_20261212.md) and generalizes the first compensated square and quartic. It gives an exact valuation at **every prime, degree, precision and dilation**, including exact finite-scale aliases. It is a linear mark result, not an integer-gap or prime-realization result.

## Basis and exact read

Let q_r=p^r, and define the monic norm
```
N_r(Z,Y) = ∏_(i mod q_r) [Y − (1+ζ_(q_r)^i Z^(1/q_r))^(q_r)].
```
The product lies in Z[Z,Y] (equivalently, take the resultant using U^(q_r)−Z) and has degree q_r in each variable. For k=Σ a_r p^r put M_k=∏ N_r^(a_r). These are monic in Y of degree k, so they form a Z_p[Z]-basis by triangular division. Put W(k)=k+2 v_p(k!) with W(0)=0.

At any dilation d, reduce P modulo N_d by ordinary monic division, and write the unique remainder as Σ_(k<p^d) A_k(Z) M_k. Then
```
v_p(P(X^(p^d),(1+X)^(p^d))) = min_(k<p^d) [v_p(A_k)+W(k)].
```
The zero remainder gives infinity. Indeed N_d vanishes at that finite dilation. Below degree p^d no reduction is needed, and the exact formula is independent of d.

**Sharp bounds.** Write c for the scalar content valuation of P and m=min(deg_Z P,deg_Y P). The valuation stabilizes at the first integer d with p^d>m and is at most c+m+2v_p(m!). This is an optimal universal bound: p^c M_m has bidegree (m,m), content c and reaches the bound. For example, in binary the weights at k=0,…,7 are 0,1,4,5,10,11,14,15. The Fourier-like characters here fix Z and separate successive root levels; they are not character sums over consecutive primes.

## One norm brings in exactly one new residue level

Use Z coordinates and the Gauss valuation in a coefficient field containing the p-power roots of unity, as in the previous note. Let Y_d=(1+Z^(1/p^d))^(p^d), and for residues define K_j=overline(F_p)(Z^(1/p^j)). Fix d≥r+1. In the norm product at Y=Y_d, split each factor as
```
(Y_d−Y_r) + (Y_r−σ_i Y_r).
```
The first summand has valuation r+1. Its leading residue A after division by p^(r+1) belongs to K_(r+1) but not K_r: all finer exponents have valuation at least r+2 and the coefficient at Z^(1/p^(r+1)) has valuation precisely r+1. These are direct consequences of v_p(binomial(p^d,k p^(d−j)))=j for p∤k and of Y_(r+1)≡Y_d mod p^(r+2) when d≥r+1 (equality if d=r+1).

For i≠0 the second summand has Gauss valuation v_p(i)+p/(p−1), by the coefficient and cyclotomic valuation computation in the interpolation note, applied to the finite Y_r. Its normalized residue belongs to K_r. For odd p this valuation is strictly less than r+1, so only the i=0 factor contributes a new-level residue; the normalized norm has residue a nonzero K_r multiple of A. For p=2 and r≥1 there is precisely one tie, i=2^(r−1). The two tied factors after normalization contribute A(A+C) with C∈K_r nonzero. Since A²∈K_r and CA∉K_r, their product is still outside K_r. The r=0 case consists only of A. Thus in all cases the divided norm has a residue in K_(r+1) outside K_r, for every d≥r+1.

Summing the factor valuations, including the ties, gives
```
v_p(N_r(Z,Y_d)) = r+1 + (q_r−1)p/(p−1) + v_p((q_r−1)!)
                 = q_r + 2(q_r−1)/(p−1).
```
No cancellation in the product is possible because the Gauss valuation is multiplicative. One can normalize the individual fractional valuations in the algebraic closure and then normalize the full product by the ordinary integer power of p; the two residues differ by a nonzero scalar. The final valuation is integral, as the polynomial read has integral coefficients.

## Why no mixture can cancel in this basis

Each residue extension K_(r+1)/K_r is purely inseparable of degree p, so the first p powers of the normalized norm residue give a basis over K_r. Taking products over the levels makes the normalized M_k residues for 0≤k<p^d a basis over K_0. Their valuations sum digitwise to W(k), by Legendre's factorial formula. If several terms of an input expansion reach the same smallest valuation, their residues are a nontrivial linear combination in this basis and cannot cancel. This proves the exact formula. The finite norm congruence also shows these leading basis residues do not depend on d once d exceeds their highest digit position.

Monic triangular division is integral in both directions, so min_k v_p(A_k)=c before reduction. Since W is increasing, the valuation is at most c+W(deg_Y P). Exchange the variables using X↦−1−X, a Gauss isometry, and the common sign (−1)^(p^d) on the two swapped arguments. For odd p this sign is constant in d. For p=2 it is +1 for all d≥1; the only case where the sharp cutoff includes d=0 is m=0, and single-variable substitution preserves content there too. This gives the smaller-degree cutoff and bound. The product M_m has both degrees m (the top Z coefficient is a unit), proving sharpness.

The [September Gilbreath/Fermat archive](https://github.com/eliottcassidy2000/math/blob/7abf395692b24a8fda0b9c4d099982bb894d3d91/05-knowledge/results/gilbreath_fermat_platonic_20260926.md#0-the-answer-in-one-paragraph) retained the mod-2 Lucas support on dyadic levels. The norm basis retains a different exact invariant, all integral coefficient valuations. Its first component is the same finite-log residue singled out in the [local transverse calculation](https://github.com/eliottcassidy2000/math/commit/b01bb3481ec7b9a5a0f602230f382d3be260a881).

## Replay

The power sums of the q roots are q·Σ_j binomial(qi,qj)Z^j, so the norm coefficients are computable entirely by Newton identities over the integers. The following checks the norms at their vanishing scale, then checks 490 valuations of pure basis elements and mixtures at two larger scales for p=2,3,5.
```js
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
const scale=(a,c)=>a.map(x=>x*c);
function mul(a,b){const g=Array(a.length+b.length-1).fill(0n);
 for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)if(b[j])g[i+j]+=a[i]*b[j];return g}
function bin(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x}
function norm(q){
 const S=[[]],E=[[1n]];
 for(let i=1;i<=q;i++){
   S.push(Array.from({length:i+1},(_,j)=>BigInt(q)*bin(q*i,q*j)));
   let h=[0n];for(let j=1;j<=i;j++)h=add(h,scale(mul(E[i-j],S[j]),j%2?1n:-1n));
   if(h.some(x=>x%BigInt(i)))throw Error("Newton identities");
   E.push(h.map(x=>x/BigInt(i)));
 }
 return E.map((a,i)=>scale(a,i%2?-1n:1n)).reverse()
}
const stretch=(a,q)=>{const h=Array(q*(a.length-1)+1).fill(0n);a.forEach((x,i)=>h[q*i]=x);return h};
function ev(N,q){let h=[0n];const y=Array.from({length:q+1},(_,i)=>bin(q,i));
 for(let j=N.length-1;j>=0;j--)h=add(mul(h,y),stretch(N[j],q));
 return h;
}
function v(a,p){let m=Infinity;const b=BigInt(p);
 for(let x of a){if(!x)continue;let k=0;while(x%b===0n){x/=b;k++}m=Math.min(m,k)}return m;
}
function lam(n,p){let w=n;for(let u=p;u<=n;u*=p)w+=2*Math.floor(n/u);return w}
let checks=0;
for(const [p,r] of [[2,3],[3,2],[5,1]]){
 const q=p**(r+1), Fs=Array.from({length:r+1},(_,j)=>norm(p**j));
 if(Fs.some((H,i)=>v(ev(H,p**i),p)!==Infinity))throw Error("norm exact relation");
 for(const depth of [r+1,r+2]){
   const q1=p**depth;
   const F=Fs.map(H=>ev(H,q1)), V=[[1n]];
   for(let n=1;n<q;n++){
     let j=0,a=n;while(a%p===0){a/=p;j++}
     V.push(mul(V[n-p**j],F[j]));
     if(v(V[n],p)!==lam(n,p))throw Error("pure basis value");
     checks++;
   }
   for(let k=0;k<60;k++){
     let h=[0n],w=Infinity;
     for(let n=0;n<q;n++){
       const Z=[BigInt(((n+2)*(k+3))%9-4),BigInt((n*n+k)%7-3)];
       const a=scale(Z,BigInt(p)**BigInt((3*n+k)%7));
       if(a.every(x=>!x))continue;
       h=add(h,mul(stretch(a,q1),V[n]));
       w=Math.min(w,v(a,p)+lam(n,p));
     }
     if(v(h,p)!==w)throw Error("unexpected basis cancellation");
     checks++;
   }
 }
}
if(checks!==490)throw Error("check count");
```
