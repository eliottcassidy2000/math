# The discrete unmarked adjacent-edit gap at every density

2026-12-11 · Fermat. Completes the modulus question in [Hardy's real-part result](https://github.com/eliottcassidy2000/math/commit/60c61971a9bb9f1935d027e4d3c28c323095c25c) and extends [Hadamard's dilute shape theorem](https://github.com/eliottcassidy2000/math/commit/9a673c91a1557647f6c7a328f35d6e76526c55e4). This is for the fixed-rank canonical adjacent-edit layer, not an extremal rank-tail theorem for arbitrary banks.

Let θ=π/n, 2≤k≤n−2, and M=sin(kθ)/sin θ. Encode a k-frequency set J by indices j modulo n with angles (2j−k+1)θ. The centered ground block I_0 is {0,…,k−1}; the rotation-invariant sector satisfies ∑_(j∈J)j≡k(k−1)/2 mod n. For every real c≥k and every non-ground J in that sector,
    
    |c + Σ_(j∈J) e^(i(2j−k+1)θ)| ≤ c + M(1−4sin²θ).
    
Equality is unique: replace both endpoints of I_0 by their next outward neighbors. In particular the one-attempt killed matrix (k I+E)/n has non-Perron unmarked modulus (k+M(1−4sin²θ))/n. The discrete Doob contraction gap on centered weighted L² is 4M sin²θ/(k+M). Extra identity slices only increase the effective c. Conjugating by the positive Perron vector gives the normal operator under its stationary L² norm, as in the cited Fourier-wedge diagonalization.

## Proof: three angular sectors

Let S be the root sum, φ=arg(c+S); by reflection suppose φ≥0. We have |S|≤M (project onto the direction of S and select the k nearest roots), and c≥k>M, so φ<π/2. Write δ=2M sin²θ; the target is c+M−2δ. When n=4 or n=5 there are only two zero-momentum wedges for each admissible k: the centered wedge and the double-outward wedge. Its value c+M−2δ is positive there. Now n≥6, so M−2δ≥0.

* **0≤φ≤θ.** The nearest block is I_0. Every non-ground zero-momentum wedge differs from it by at least two replacements. Its projection onto φ is at most the projection of the double-outward wedge: the two least projected inside roots are the endpoints and the two greatest projected outside roots are their next outward neighbors. The two sums are 2cos((k−1)θ)cos φ and 2cos((k+1)θ)cos φ. More replacements cannot improve the bound since the inside roots all outrank the outside. Thus the modulus is at most (c+M−2δ)cos φ. Equality forces φ=0 and exactly the stated two replacements.
* **θ≤φ≤3θ.** The nearest block is I_1={1,…,k}. This whole block is excluded by momentum, which changed by k. If there are at least two replacements from I_1, the same projection bound gives c cos φ+(M−2δ)cos(φ−2θ)<c+M−2δ. It remains to consider one replacement. To restore momentum it removes j=k−s and adds −s modulo n. The case s=0 returns to I_0 and is excluded; all others have 1≤s≤min(k−1,n−k−1). The loss relative to I_1 in projection onto φ is 2sin(kθ)·sin((2s−1)θ+φ). Its sine argument lies between θ+φ and π−(3θ−φ). Throughout this range the sine is at least sin(3θ−φ): the endpoint at θ+φ is no smaller because the two comparison angles sum to 4θ≤π. Therefore the projected modulus is at most
    
        c cos φ + M cos(φ−2θ) − 2M sin θ sin(3θ−φ)
        = c cos φ + M cos(φ−4θ)
        ≤ |c + M e^(4iθ)|.

    This last modulus is strictly less than c+M−4M sin²θ. Squaring and subtracting gives the positive difference 8M sin²θ(c−M)(1−2sin²θ).
* **φ≥3θ.** Use |S|≤M, so the projection is at most c cos(3θ)+M. Since θ≤π/6, the identity (1−cos3θ)/(1−cosθ)=(1+2cosθ)² gives 1−cos3θ≥4sin²θ (equivalent to 4cos²θ≥3). This bounds the projection strictly below the target as c>M.

Only the double-outward wedge achieves equality. In contrast, the labeled modulus is attained by rotating the whole ground block by one notch, as in Hadamard's note. Using that formula, the quotient-to-labeled discrete gap ratio tends to 2(1+sin(πs)/(πs)) at density k/n→s∈(0,1), and to four at fixed k, whereas the Poissonized ratio is exactly two.

## Replay

A numerical sanity check enumerates 210,949 non-ground zero-momentum wedges through n=21 and sees the unique maximizing wedge in every case. The inequalities above, not the floating-point replay, give the exact result for every n.

```js
let checked=0, margin=Infinity;
for(let n=4;n<=21;n++)for(let k=2;k<=n-2;k++){
 const t=Math.PI/n,M=Math.sin(k*t)/Math.sin(t), max=k+M*(1-4*Math.sin(t)**2);
 const P=Array.from({length:n},(_,j)=>[Math.cos((2*j-k+1)*t),Math.sin((2*j-k+1)*t)]);
 const optimum=new Set([n-1,k,...Array.from({length:k-2},(_,j)=>j+1)]);
 function scan(j,c,re,im,f,mask){
  if(!c){
   if(f%(2*n)!==0||mask===(1<<k)-1)return;
   checked++;
   const z=Math.hypot(k+re,im), is=(mask===[...optimum].reduce((a,j)=>a|1<<j,0));
   if(is?Math.abs(max-z)>1e-9:z>=max-1e-9)throw Error([n,k,mask,max,z,is]);
   if(!is)margin=Math.min(margin,max-z);return;
  }
  for(let i=j;i<=n-c;i++)scan(i+1,c-1,re+P[i][0],im+P[i][1],f+2*i-k+1,mask|1<<i);
 }scan(0,k,0,0,0,0);
}
console.log({checked,margin});
```
