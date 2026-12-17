# Any two affine frieze ports have an exact nonsplit convolution law

The [single zero-anchor histogram](https://github.com/eliottcassidy2000/math/blob/29a8a4423627c0a30ed33b7fb1b958b67a379bab/research/frieze-hidden-pairing-single-zero-count-tomography.md) determines the homogeneous alternating pairing blocks, and the [named affine formula](https://github.com/eliottcassidy2000/math/blob/c9cee6231f69a8a6a0a3a139ebbd4430d0e06490/research/frieze-affine-anchor-kernel-exact-field-and-split-lift-count.md) treats many ports over a field or with split anchor maps. At two ports there is an exact extra simplification that needs **no split assumption** at a prime power.

## Two numbers beyond the homogeneous histogram

Let R=Z/p^e, V an R-module with an alternating pairing B into R, and K the common kernel of the named anchor reads. Two consistent anchor reports specify cosets u+K and v+K. Let μ₀ be the law of B(x,y) for independent uniform x,y in K.

For a coset w+K, let t_w be the smallest t from 0 through e such that some w' in that coset satisfies p^t B(w',K)=0. Equivalently p^t B(w,·)|_K lies in the image of p^t B(K,·)|_K (with an immaterial sign). This is a finite linear-submodule test; no free or unimodular lift is assumed. Set τ=max(t_u,t_v). Choose u',v' with those annihilation conditions at τ and set b₀=B(u',v'). Retain b₀ only modulo p^(e−τ). It is well defined: changing either representative by an element of K still satisfying the condition changes each cross term and the extra K-pair term by a multiple of p^(e−τ).

**Exact law.** For independent uniform U in u+K and V' in v+K, the law of B(U,V') is μ₀, shifted by b₀ and convolved with the uniform law on the additive ideal
```
I_τ = p^(e−τ) R.
```
Thus the number of realizations at a target z is precisely the number of homogeneous pairs whose bracket is z−b₀ **modulo p^(e−τ)**, divided by p^τ. This is a statement about ordered pairs, not just their zero count.

## Proof by averaging one column

For a character indexed by p^t a with a a unit, consider the expectation of that character of B(U,V'). If t<t_u, average over the K part of V' first: every possible U then has a nontrivial character on K, so the answer is zero. If t<t_v, average in the opposite order for the same conclusion. For t≥τ, use u',v' and bilinearity. The two affine cross terms are killed by the character, so the answer is the homogeneous Fourier coefficient times the character of b₀. The additive subgroup I_τ has precisely the characters with t≥τ as its annihilator, giving the convolution formula. The trivial character fits the same statement with t=e.

The compression is exact in both directions for this readout. The homogeneous coefficient at every p^t a is strictly positive: averaging over y makes it the fraction of x in K with p^t B(x,K)=0, including x=0. Hence the first nonvanishing valuation of the affine Fourier transform is exactly τ (with τ=e for the uniform law). At that valuation the phase of the character with a=1 recovers b₀ modulo I_τ. Given μ₀, two port pairs have the same complete bracket law exactly when they have the same τ and this same residue. This recovers the law, not the named affine cosets. At three ports the named anchor restriction in the previous result is still needed.

## Example where the homogeneous count alone is wrong

Take R=Z/p², the standard symplectic plane V=R² and K=pR². Every homogeneous pair has bracket zero. For u=e₁,v=0, τ=1 and the law is uniform on pR. For u=e₁,v=e₂, τ=1 still, but b₀=1 mod p and the law is uniform on 1+pR, never zero. This has identical homogeneous read and identical precision loss, but the marked residual shift differs. In particular the homogeneous form is zero while the nonzero-anchor pairing on the ambient space need not factor through that zero form.

I replayed 525 exact finite comparisons over seven choices of prime, precision, and ambient dimension, with generated two-column kernels and independently chosen affine cosets:

```js

let seed=20261217,checks=0,nonsplit=0;
function rand(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return(seed>>>12)%n;}
for(const [p,e,d] of [[2,1,4],[2,2,4],[2,3,2],[2,3,4],[3,1,4],[3,2,2],[3,2,4]]){
 const q=p**e, mod=x=>(x%q+q)%q;
 const add=(x,y)=>x.map((z,i)=>mod(z+y[i]));
 const dot=(x,y)=>{let z=0;for(let i=0;i<d;i+=2)z+=x[i]*y[i+1]-x[i+1]*y[i];return mod(z);};
 const v=()=>Array.from({length:d},()=>rand(q));
 for(let k=0;k<75;k++){
  let K=[Array(d).fill(0)];for(let a=0;a<2;a++){const b=v(),Z=new Map();for(const x of K)for(let j=0;j<q;j++){const y=add(x,b.map(z=>j*z));Z.set(y.join(),y);}K=[...Z.values()];}
  const u=v(),w=v(),rep=(x,t)=>K.map(z=>add(x,z)).find(z=>K.every(y=>dot(z,y)%(p**(e-t))===0));
  let t=0;while(!rep(u,t)||!rep(w,t))t++;const shift=dot(rep(u,t),rep(w,t));
  const small=p**(e-t),hom=new Uint32Array(small),aff=new Uint32Array(q);
  for(const x of K)for(const y of K){hom[dot(x,y)%small]++;aff[dot(add(x,u),add(y,w))]++;}
  for(let z=0;z<q;z++)if(aff[z]*p**t!==hom[(z-shift+q)%small])throw Error("affine count");
  checks++;
 }
}
if(checks!==525)throw Error("census");

```

No assumption that a physical Mondrian edge realizes this pair of anchor cosets is used. The result does not certify a common higher-port completion or an absolute-shtuka gluing.
