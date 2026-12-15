# Exact pair visibility in the integral angular Fourier filtration

The [second-digit calculation](https://github.com/eliottcassidy2000/math/blob/2434eac4f97c24ff537ea5d4d7e6f335aa5b3e4f/research/scalar-angular-first-genuine-second-digit-wild-gap-depth-two.md) finds the first witness that sees beyond the bottom digit. There is an exact *pointwise* law at every depth, also for mixed cyclic exponents. This is a forward reading of two test samples, not the [inverse problem of hiding two output changes](https://github.com/eliottcassidy2000/math/blob/da1a1c4c0b6bad053bc570ae5ce8c5e5f2c5cb47/research/scalar-angular-two-mark-exact-carry-all-depths.md).

Let B be abelian of exponent p^a, p odd. Take η=ω^j nontrivial, O=Z_p[ζ_(p^a)], π=ζ_(p^a)−1, and e=p^(a−1)(p−1). For x,y∈B, let h be the least positive depth at which their reductions in B/p^hB are not in the same orbit under multiplication by units u satisfying η(u mod p)=1. If there is no such h, the points are invisible to all η-angular reads. Otherwise the first depth of the **true integral angular Fourier filtration** at which a normalized read distinguishes them is
```
p^(a−1) j + e(h−1).
```
Thus, for example, the pair (1,1),(1,6) on (Z/25)² costs 30 at weight two. But x and −x are never separated at that weight, although their digits can differ at the first position. The relevant address is the cyclic mark *and* its tame phase, not the bare digit string or just the cyclic mark.

## Proof

The [angular orbit transform](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md) gives the Fourier image on the true fixed sector as Gauss scalar times the O-span of rows p^(d−1)wχ, indexed by dual cyclic marks of order p^d. The unweighted wχ evaluates η(b) when χ(x)=ζ_p^b with b nonzero and zero otherwise. Its values are 0 or Teichmüller units; distinct values remain distinct mod π. The Gauss scalar has valuation p^(a−1)j in the convention of the [wild-fixed result](https://github.com/eliottcassidy2000/math/blob/5b350cbada8f87600e13fbd2d72ba12adf7c5b5a/research/weil_scalar_angular_fourier_wild_fixed_digit_gap.md).

Rows of order ≤p^d factor through B/p^dB and are invariant under the kernel of η acting by units. Conversely these rows distinguish any different kernel orbits there. If both reduced points are nonzero and generate different cyclic marks, the corresponding columns of the angular matrix of B/p^dB are linearly independent over Q_p by reciprocal invertibility. If they are on the same cyclic mark but disagree in η-phase, the columns differ by a nontrivial unit and are nonzero. If exactly one is zero, its column is identically zero and the other is nonzero. Therefore the first differing row is of order exactly p^h and its unweighted difference is a unit.

All image combinations have difference divisible by the Gauss scalar times p^(h−1). Dividing by a smaller π-power, whenever it yields an integral function, cannot expose a difference. Conversely the single separating row divided by the claimed π-power is integral everywhere and distinguishes the pair. No assumption is made that fixed residue digits lift into this integral filtration.

In particular, at a precision between the h and h+1 steps, the full family of reads gives exactly
```
1 + ((p−1)/gcd(j,p−1)) * #{nonzero cyclic subgroup marks of B/p^hB}.
```
There is one class at zero and the stated number of tame phases per nonzero mark. This is a count of distinguishable addresses using the whole read family, not the number of probes needed to distinguish every address.

The same argument recovers the first use of any higher digit: to distinguish some pair agreeing modulo p^k but not modulo p^(k+1) up to η-kernel units, the threshold is p^(a−1)j+ek. It is attained even on a cyclic summand of maximal depth by the zero point and p^k times its generator. The result is about the scalar angular comparison, not a transfer to the Lean projective endpoint.

## Exact finite replay

Directly enumerate the first differing row and the first separating orbit at 3 and 5, including two mixed-depth cases. Calculations use only residues.

```js
(()=>{
const pw=(x,e,p)=>{let s=1;while(e-->0)s=s*x%p;return s;};
for(const [p,A] of [[3,[2,1]],[3,[2,2]],[5,[2,1]]]){
 const a=Math.max(...A),N=p**a,n=A.reduce((s,e)=>s*p**e,1),D=A.map(e=>p**e);
 const V=Array.from({length:n},(_,u)=>D.map(d=>{const x=u%d;u=Math.floor(u/d);return x;}));
 const valuation=x=>{if(!x)return a;let t=0;while(x%p===0){x/=p;t++;}return t;};
 const order=v=>Math.max(...v.map((x,i)=>Math.max(0,A[i]-valuation(x))));
 for(let j=1;j<=p-2;j++){
  const rows=V.filter(v=>order(v)>0).map(v=>[order(v),V.map(x=>{const t=v.reduce((s,c,i)=>s+c*x[i]*(N/D[i]),0)%N;return t%(N/p)?0:t?pw(t/(N/p),j,p):0;})]);
  const K=Array.from({length:N},(_,i)=>i).filter(k=>pw(k%p,j,p)===1);
  for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
   let direct=Infinity;for(const [h,v] of rows)if(v[x]!==v[y])direct=Math.min(direct,h);
   let pred=Infinity;for(let h=1;h<=a;h++)if(!K.some(k=>D.every((d,i)=>(V[x][i]-k*V[y][i])%Math.min(d,p**h)===0))){pred=h;break;}
   if(direct!==pred)throw Error([p,A,j,x,y,direct,pred]);
  }
 }
}
})()
```

Three archive routes: the [first genuine reduced second digit](https://github.com/eliottcassidy2000/math/blob/2434eac4f97c24ff537ea5d4d7e6f335aa5b3e4f/research/scalar-angular-first-genuine-second-digit-wild-gap-depth-two.md) is the contrasting cheaper model; the [marked-switch calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/34618ed00516d6cf9ad1f8c54a58f60a50167b22/notes/scalar-angular-marked-switch-depth-and-integral-cost.md) shows that first visibility and inverse denominator cost are different observables; the [abstract first-digit Smith atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/b09a7b6a614eec63cf4bc581e8439a1ac2455f66) provides the marked image-versus-lift distinction.
