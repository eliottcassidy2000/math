# Appending at the top of the Gilbreath reset interval integrates the slack by Pascal's rule

The [anchored reset interval](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md) and the [deepest-deficit envelope](https://github.com/eliottcassidy2000/math/blob/1f4032dc45604b16fde42ee5b40179866832eef8/research/gilbreath-terminal-reset-exact-deepest-deficit-and-height-three-hole.md) ask which candidate next integers reset to one. The top candidate does more than reset: it gives an exact law for the **next** right-edge certificate.

Write the old edge as odd endpoint p, even off-wall entries, final wall 1. Let x=(x₀,…,x_(m−1)) be the even entries divided by two and **read from the wall outward**, omitting the final 1. Put S=p+2Σx+1. Define the signed slack word in that same order by

    d_i=1+Σ_(j<i)x_j−x_i.

The full reset interval exists iff all d_i≥0. Append the top odd endpoint q=S+1, whether or not the old interval is complete. Then the new apex is 1, and the new slack word is exactly

    d' = (0, d₀, d₀+d₁, …, d₀+⋯+d_(m−1)).

In particular a complete interval remains complete. More surprisingly, starting from an incomplete edge, **repeated upper-end appends eventually repair it iff the first nonzero old slack is positive**. A negative first nonzero slack survives forever as the first nonzero bit of the signed slack word, shifted one address each time. The all-zero word stays all zero.

## Exact transfer

The first folded value for q=S+1 is 2(1+Σx). Since every later even entry can be subtracted before reaching the old wall, the last even parent of the new apex is 2 and the apex is 1. From the bottom outward, the new even entries divided by two are

    x'_i=1+Σ_(j<i)x_j     (0≤i≤m).

The old entries can also be recovered from successive differences of x'. Substituting into d'_i=1+Σ_(ℓ<i)x'_ℓ−x'_i gives d'_i=Σ_(j<i)d_j, including d'_0=0. After k upper appends, at index i the contribution of the old d_j is binom(i−j−1,k−1)d_j, for j≤i−k and k≥1. At i=k+ℓ its coefficient equals binom(k+ℓ−j−1,ℓ−j). If the first nonzero old entry is d_(j₀), then at each fixed ℓ≥j₀ this is a polynomial in k with leading coefficient d_(j₀)/(ℓ−j₀)!. There are only finitely many such ℓ, so all become positive when that sign is positive. The case ℓ=j₀ also shows the persistence when it is negative.

At the *second* highest endpoint q=S−1 the last even parent is 0, so the apex still resets. The new entries are x''_i=Σ_(j<i)x_j. Consequently its slack is d''_i=Σ_(j<i)d_j+1−i. This gives an exact preservation test even at the adjacent endpoint: all these prefix sums must be at least i−1. For example the complete edge x=(1,2) becomes incomplete there (the new slack is (1,0,−1)), while the upper endpoint preserves completeness. No result here assumes these two candidate endpoints are prime, let alone consecutive. The top-end branch can be followed unconditionally as a modeled tape but does not prove the actual prime-2 wall.

Archive transfers: [curried Pascal horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) retain the order before iterating the difference operator; [guarded boundary reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/folded-boundary-read-versus-contiguous-budget.md) separate the reset boundary from the interval behind it; and [the exact Collatz signed-page construction](https://github.com/eliottcassidy2000/math/commit/75688201c54f72d7da4aa352f4cbaa100a823fca) separates a named advancement branch from the trajectory selected by arithmetic. The relevant operator is strict prefix sum, literally the same operation that builds simplex-number columns; the signed earliest defect, not the final total, controls its eventual positivity.

~~~js
const slack=x=>{let s=1;return x.map(a=>{let z=s-a;s+=a;return z;});};
const T=d=>{let s=0;return [0,...d.map(a=>s+=a)];};
function append(x,e=0){
 let b=x.reduce((s,a)=>s+a,1-e),r=[b];
 for(const a of x.slice().reverse()){b=Math.abs(b-a);r.push(b);}
 if(Math.abs(2*b-1)!==1)throw Error("not a reset");
 return r.reverse();
}
for(let n=0;n<=7;n++)for(let m=0;m<5**n;m++){
 let u=m;const x=Array.from({length:n},()=>{const a=u%5;u=Math.floor(u/5);return a;});
 const d=slack(x),y=slack(append(x)),z=slack(append(x,1));
 if(y.join()!==T(d).join()||z.some((v,i)=>v!==y[i]-i+1))throw Error([x,y,z]);
}
function binom(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;}
const d0=slack([0,5,1,3]);let x=[0,5,1,3];
for(let k=1;k<=12;k++){
 x=append(x);const d=slack(x);
 for(let i=0;i<d.length;i++){
  let n=0n;
  for(let j=0;j<d0.length&&j<=i-k;j++)n+=binom(i-j-1,k-1)*BigInt(d0[j]);
  if(BigInt(d[i])!==n)throw Error("Pascal");
 }
}

~~~
