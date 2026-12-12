# All-prime lift counts for the four-vertex Catalan Pfaffian

December 12, 2026. The 8/9 repeated-root corner in [Gauss's four-vertex path chart](https://github.com/eliottcassidy2000/math/blob/bcb0f1f9241e058daa4e4b4209013d8ca0061796/05-knowledge/results/gauss_six_type_64_tiling_quotients_and_catalan_pfaffian_20261212.md) has very different local continuations. The joint Pfaffian and defect congruences split among all four odd prime classes modulo eight; at 2 there is a sharp obstruction already at moduli 16 and 4. All statements count local weighted charts, not more ordinary binary tournaments.

Write P=1−xz+y and s=3+x²+y²+z² for the signed Pfaffian and the quadratic coefficient of the skew characteristic polynomial. Put u=x+z, v=y−1, so that
```text
D = s−2P = u²+v²,      P = x²−ux+2+v.
```
Both changes are integral and invertible. Let N≥1, and 1≤k,l≤N. Count (x,u,v) modulo p^N with p^k|D and p^l|P.

## Odd primes

Let r be the number of roots of x²=−2 in F_p, i.e. r=2 for p=1 or 3 mod 8 and r=0 for p=5 or 7 mod 8.

* **p=3 mod 4:** The answer is
  `r p^(3N−2 ceil(k/2)−l)`.
  The sum of two squares is anisotropic at this prime, so D forces u,v to be multiples of p^ceil(k/2). For every allowed u,v, the Pfaffian equation in x has r roots modulo p and each lifts uniquely to p^l, giving r p^(N−l) choices. This recovers Gauss's count at 3, but at p=7 mod 8 nothing lifts, even at the first digit.

* **p=1 mod 4:** Put h=max(0,k−2). The answer is
  ```text
  2(p−1−r) p^(3N−k−l−1)
  + r p^(3N−l−2−h) · [1+h(1−1/p)].
  ```
  The first term counts smooth residues on the two split lines. Fix i²=−1 modulo p. On the line v=±iu, the Pfaffian equation is x²+2−u(x∓i)=0. The excluded value x=±i gives the nonzero constant 1. Thus each line has p−1 solutions, of which r are at u=v=0. At every other solution, D has unit derivative transverse to the line and P has unit derivative along the line with x fixed. The local two-condition system takes one factor p for each additional digit of either equation. This gives the first term.

  At the crossing u,v=0 modulo p, each root x²=−2 lifts uniquely for fixed u,v, with r p^(N−l) choices of x. Lift i to modulo p^N and use the invertible variables A=u+iv, B=u−iv. Both are multiples of p. After dividing each by p, the product condition is v_p((A/p)(B/p))≥h. Of independent uniform coordinates modulo p^(N−1), its fraction is p^(-h)[1+h(1−1/p)]: split into v_p(A/p)≥h and the h exact valuations below h. Multiplying by p^(2N−2) and the x count gives the second term.

Hence p=1 mod 8 has both smooth and crossing contributions, p=3 only the crossing branch, p=5 only smooth branches, and p=7 none. The r=2 branches at u=v=0 are controlled by the separate quadratic field Q(√−2), not just by the Gaussian factorization of D.

## The dyadic cutoff and the other Pfaffian sign

At p=2 the exact count is
```text
k=1 or 2:  2^(3N−l−2)
k=3:       2^(3N−l−3)
k≥4,l=1:   2^(3N−1−k)
k≥4,l≥2:   0.
```
Indeed even D forces u and v to have the same parity. If both are odd, P is odd for every x. Thus even P forces u,v,x all even. For k≤2 this suffices and solving the Pfaffian congruence determines v modulo 2^l from any even u,x. At k=3, require u/2 and v/2 to have the same parity. This costs one bit if l=1. If l≥2 then v=2 modulo 4 is forced by P, so the one bit instead forces u=2 modulo 4.

For k≥4 the defect requires u,v divisible by 4. If x is even then P is now 2 modulo 4, giving the obstruction for l≥2. For l=1 the sole Pfaffian condition is even x. If k=2j, the defect requires u,v both divisible by 2^j; if k=2j+1, additionally their quotients must have matching parity. In either case the defect takes exactly k bits and even x takes one additional bit.

There is also an asymmetry between the signed defects. The opposite sign is
```text
s+2P = 4+(x−z)²+(y+1)².
```
It is **never 0 modulo 16**, with or without a Pfaffian condition: if the two squared arguments have unlike parity the result is odd; if both are odd its residue is 6 or 14; if both are even the residue is 4,8 or 12. Thus arbitrarily deep dyadic defect lifts with even Pfaffian exist only on the s−2P branch, and none of those have Pfaffian divisible by 4. This separates the signs even though the determinant uses P².

## Replay

The following Node.js checks 148 joint cells from residue spaces totaling 31,810,682 triples. The result is a local discriminant-chart calculation, not an integer point theorem or a new proof of Catalan.
```js

const f=(p,N,k,l)=>{
 if(p===2){
  if(k<=2)return 2**(3*N-l-2);
  if(k===3)return 2**(3*N-l-3);
  return l===1?2**(3*N-1-k):0;
 }
 const r=Array.from({length:p},(_,x)=>x).filter(x=>(x*x+2)%p===0).length;
 if(p%4===3)return r*p**(3*N-2*Math.ceil(k/2)-l);
 const h=Math.max(0,k-2),cross=r*p**(3*N-l-2-h-1)*(p+h*(p-1));
 return 2*(p-1-r)*p**(3*N-k-l-1)+cross;
};
let checks=0,cells=0;
for(const [p,max] of [[2,6],[3,4],[5,2],[7,2],[11,2],[13,2],[17,2],[23,1],[41,1]]){
 for(let N=1;N<=max;N++){
  const n=p**N,V=Array.from({length:N+1},(_,k)=>p**k),H=Array.from({length:N+1},()=>Array(N+1).fill(0));
  for(let u=0;u<n;u++)for(let v=0;v<n;v++){
   const d=u*u+v*v;if(d%p)continue;let k=1;while(k<N&&d%V[k+1]===0)k++;
   for(let x=0;x<n;x++){
    const w=x*x-u*x+2+v;if(w%p)continue;let l=1;while(l<N&&w%V[l+1]===0)l++;
    H[k][l]++;
   }
  }
  checks+=n**3;
  for(let k=1;k<=N;k++)for(let l=1;l<=N;l++){
   let sum=0;for(let a=k;a<=N;a++)for(let b=l;b<=N;b++)sum+=H[a][b];
   if(sum!==f(p,N,k,l))throw Error(JSON.stringify({p,N,k,l,sum,c:f(p,N,k,l)}));
   cells++;
  }
 }
}
console.log(checks,cells);
```
