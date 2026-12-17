# Exact lowest-layer law for the Mondrian square ladder

[Euler's folded-normal result](https://github.com/eliottcassidy2000/math/blob/f5e891e0518ab5ef14d22f6815b1fa2838823720/research/mondrian-square-ladder-folded-normal-prime-precision.md) studies excess of order √J. At fixed distance from the floor, the extra v_p(n) digit cannot be dropped: it changes the leading constant. The axis count and this digit are not independent at finite J, but they have an exact common two-state transfer.

Fix p>24 prime and take n uniformly in p^J<n<p^(J+1). Write E=v_p(M_n), B=b_p(m), m the odd element of (n−1,n), and V=v_p(n). The [stage formula](https://github.com/eliottcassidy2000/math/blob/86b885fc951db3f3d24b1081f48cb1ec3781d1e9/research/mondrian-square-strip-ladder-minimum-normalized-side.md) is E=max(B,J+V−B).

**Local theorem.** For integer h with r=2h−J≥0 fixed (along the appropriate parity of J),

    √J Pr(E≤h) → √[2(p−1)/(π(p+1))] · [ r+1 − (1−p^(-(r+1)))/(p−1) ].

In particular, right at the minimum, the factor multiplying the local Gaussian coefficient is 1−1/p for even J, versus 2−1/p−1/p² for odd J. None of these fixed-layer constants comes from simply treating the extra valuation as zero.

## Exact marked transfer

For the calculation initially sample m uniformly among odd numbers in [p^J,p^(J+1)) and choose n=m or m+1 by a fair coin. This is uniform n in the entire block including the first endpoint. Define V=min(J,v_p(n)) and use the model E=max(B,J+V−B) at that endpoint too; remove n=p^J (whose model E is J) at the end.

Let L_s be the number of plus states among s **new** steps of a Markov chain started at plus. Its stay probability is (p+1)/(2p). The exact joint tail is

    Pr(V≥k, B=b) = p^(-k) Pr(L_(J−k)=b−k),  0≤k≤J.

Indeed, read the suffix signs X_i, plus meaning floor(m/p^i) odd. For unconditioned digits, the fair leading parity and independent lower digit parities give the stationary reversible chain, then odd m fixes X_0=plus. On an event V≥k, the k trailing digits are all 0 for the n=m coin, or all p−1 for n=m+1. Both strings have even digits and therefore force X_0=…=X_k=plus. Each string has chance p^(-k) even after conditioning on m odd: given the string, X_k is still fair before conditioning. The remaining chain, read outwards from X_k, starts at plus and has the original transition probabilities. This retains the same suffix instead of redrawing a fresh valuation.

With a=J−h and r≥0, the exact model CDF, before endpoint removal, is

    Pr(a≤L_J≤h) − Σ_(k=1)^min(J,r+1) p^(-k) Pr(L_(J−k)=a−1).

To see this, start with the interval [a,h] that would suffice for V=0. At each b in that interval the failure condition is V≥b−a+1. Substitute k=b−a+1 into the marked transfer. Every correction lands on the *same* lower lattice site a−1, with a different time length. The correction is zero for k>J; the CDF is zero for r<0. Multiply by the full block size (p−1)p^J, subtract 1 when h≥J, then divide by (p−1)p^J−1 for the actual stage law.

## Local estimate

For fixed k and bounded displacement from (J−k)/2, the mass of L_(J−k) at an integer point is asymptotic to c_p/√J, with c_p=√[2(p−1)/(π(p+1))]. For completeness, Fourier invert the transition matrix P diag(e^(it),1) with initial row plus and terminal column of ones. Near 0 its simple top eigenvalue has log it/2−τ²t²/2+O(t³), τ²=(p+1)/(4(p−1)), either by differentiating the quadratic characteristic polynomial or using the signed transfer above. Its amplitude at zero is 1; the second eigenvalue at zero is 1/p. At every t∈[−π,π] except 0 the spectral radius is <1: equality in the triangle inequality for a maximal entry of an eigenvector forces equal coordinate magnitudes and aligned weighted coordinates in both rows, hence the eigenvector is constant, and the two column phases must agree. The Gaussian neighborhood in the inversion yields the stated local mass. In the CDF there are r+1 central sites and r+1 fixed suffix corrections. Summing their coefficients gives the theorem.

The proof move of folding only *after* accounting for an integral boundary is also visible in the [golden norm clock](https://github.com/eliottcassidy2000/math/blob/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0/research/first-42-divisor-clock-fibonacci-full-period.md) (squaring loses the determinant sign), the [Paley winding budget](https://github.com/eliottcassidy2000/math/blob/1927d6b7aba3d6a5c886eb3219130659a818eeda/research/paley-seven-selected-winding-all-integral-directions-and-large-moduli.md) (one named omitted direction changes the minimum), and the [marked Collatz square-chord stopping rule](https://github.com/eliottcassidy2000/math/blob/1b3962fbf5112979c6a9684eae8df65d10820995/research/first-42-collatz-square-chords-pin-the-odd-run-end.md) (a suffix detects the first exit). These are comparisons of proof moves, not a transfer of any conjecture.

## Integer replay

The following verifies every finite model CDF for four short blocks. For p below the ladder's range the test means only the abstract digit model.

```js
function occ(p,J){
 let a=[1n],b=[0n],u=BigInt((p+1)/2),v=u-1n,arr=[[1n]];
 for(let j=1;j<=J;j++){
  const c=Array(j+1).fill(0n),d=c.slice();
  for(let i=0;i<a.length;i++){c[i+1]=u*a[i]+v*b[i];d[i]=v*a[i]+u*b[i];}
  a=c;b=d;arr.push(a.map((x,i)=>x+b[i]));
 }
 return arr;
}
function formula(p,J,h,C){
 const lo=J-h, hi=h;
 if(lo>hi)return 0n;
 const get=(l,b)=>C[l][b]??0n;
 let z=0n;
 for(let b=lo;b<=hi;b++)z+=get(J,b);
 for(let k=1;k<=Math.min(J,hi-lo+1);k++)z-=get(J-k,lo-1);
 return BigInt(p-1)*z;
}
for(const [p,J] of [[3,7],[7,5],[29,3],[31,3]]){
 const A=p**J,C=occ(p,J),counts=Array(2*J+2).fill(0n);
 for(let m=A;m<p*A;m+=2){
  let B=0;for(let i=1,d=p;i<=J;i++,d*=p)B+=Math.floor(m/d)%2;
  for(let n=m;n<=m+1;n++){
   let k=0;for(let a=n;a%p===0&&k<J;a/=p)k++;
   counts[Math.max(B,J+k-B)]++;
  }
 }
 let z=0n;
 for(let h=0;h<=2*J;h++){z+=counts[h];if(z!==formula(p,J,h,C))throw Error([p,J,h,z,formula(p,J,h,C)]);}

}
```
