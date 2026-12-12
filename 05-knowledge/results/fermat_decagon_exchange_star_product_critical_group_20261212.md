# The full critical group of the decagon seam exchange graph

2026-12-12 · Fermat. [Cauchy's payer metric](https://github.com/eliottcassidy2000/math/commit/926f3563b22591691906121eec8e08059ab5bd10) makes the physical three-replacement graph the Cartesian product S_k □ S_k of two k-leaf stars. Here is its complete integral critical group, and the unequal-star extension. No Fourier transform or averaging over leaves is needed, so the 2-primary factors are included.

Write C_n for the cyclic group of order n. For k≥2 the exact group in invariant-factor form is
     
    K(S_k □ S_k) = C_2^((k−2)^2) ⊕ C_(2(k+2))^(2k−3) ⊕ C_(2(k+1)(k+2)).
     
For example the nine-fill graph has C_8 ⊕ C_24, not merely tree count 192. At k=4 it is C_2^4 ⊕ C_12^5 ⊕ C_60. Every marked twist with the same number of arms has this same group; the group of the unmarked exchange graph cannot recover the entrance bipartition.

[Hadamard independently obtained the equal-star group](https://github.com/eliottcassidy2000/math/commit/3ceed9d95f703ccb823d6740eb1c0d48979b0b1a) and also computed the budget-five rook graph. The unequal-star collision rule below is the extension of that overlap.

## Rectangular theorem

For k,l≥2 put A=k+2, B=l+2, T=k+l+2, and
     
    g = gcd(A,B) · 2^[v_2(A)=v_2(B)].
     
The direct-product decomposition (not necessarily sorted invariant factors) is
     
    C_2^((k−2)(l−2)) ⊕ C_(2A)^(l−2) ⊕ C_(2B)^(k−2)
       ⊕ C_g ⊕ C_(2ABT/g).
     
The exponent is 2ABT/g: both 2A and 2B divide it (the bonus 2 occurs only when T is even), and g divides it by the Smith presentation. For S_2 □ S_3 this gives C_8 ⊕ C_280, even though the nonzero eigenvalues have least common multiple 420; in particular eigenvalue 3 does not force 3-torsion. If g=1 omit that factor. The next paragraph realizes unequal payer pools in actual decagon charts with specified triangles forbidden. The bonus factor of 2 in g is a collision precisely when the two valuations agree, rather than a universal factor of twice their gcd.

## Physical asymmetric chart with selected lines barred

Cauchy's literal four mode sets make a Hamming square with side 5 and antipodal distance 10. Equality of both length-ten geodesics forces each triangle incidence to depend on at most one payment bit: the two toggle sets are disjoint and the double-payment mode toggles their union. A single-payment mode adds one net triangle, so with distance five it makes three additions and two deletions. Barring an added triangle suppresses exactly that payment without suppressing the other one.

On the left arm the line {0000,1000,2000} occurs exactly when X is paid and {2002,2012,2022} exactly when Y is paid; the corresponding lines on the right are their reflections. Take an even host arm count n≥max(k,l,2), with odd numbers of each type. Choose any k arms for X and any l arms for Y; bar the corresponding triangle on each ineligible arm. Leave both seam-center payments available. A fill paying both on the seam attains the original minimum, so every new minimum belonged to the original family and locality still holds. Exactly the eligible payer choices remain. The literal edit metric gives the claimed rectangular star product on this forbidden-line chart.

## Integral leaf split

Use column Laplacians. Leaf-sum zero vectors form a primitive free subgroup of rank k−1, with eigenvalue one. Let f be the first leaf column and v the sum of all leaves minus k f. In the zero-sum subgroup v is primitive (its coefficients in the differences with f are all 1), so complete v to an integral basis. Let u be the sum of the center and all leaves. Then u,f,v and the k−2 further differences form an integral basis; the three distinguished columns satisfy
     
    Lu=0,  Lf=−u+(k+1)f+v,  Lv=v.
     
Write M_a for this 3×3 block with a=k+1. Thus L is integrally similar to M_a ⊕ I_(k−2), with no division by k. The Cartesian-product Laplacian is a tensor sum. Its blocks are scalar 2 repeated (k−2)(l−2), 3×3 blocks M_a+I repeated l−2 and M_b+I repeated k−2, and the 9×9 core M_a⊗I+I⊗M_b, with b=l+1. Each M_a+I has determinant 2(a+1). In the original basis (center,f,v), M_a has columns (k,−k,−1), (−1,1,0), (0,0,1), so rows center,v and columns center,f of M_a+I have determinant −1. Thus its only nonunit cyclic factor is C_(2(a+1)).

## Universal three-cell presentation of the core

Name the nine tensor generators in row-major order (x,y,z,p,q,r,s,t,w) with factors ordered (u,f,v). Reading its columns as relations gives
     
    -x+b y+z, z, -x+a p+s, s,
    -y-p+(a+b)q+t+r, -z+(a+1)r+w,
    -s+(b+1)t+w, 2w.
     
Eliminate z,s,x,y,w using their unit coefficients. Then replace p by p' + bq. The generator q is free, and the remaining torsion has relation matrix
     
    [ a+b    -b      -b  ]
    [  0    -(a+1)   b+1 ]
    [  0    2(a+1)    0  ].
     
The gcd of entries is one. For A=a+1, B=b+1, its determinant has absolute value 2ABT and the gcd of all 2×2 minors is the gcd of TA, TB, b(A+B), and 2A. For the last term use gcd(b,b+1)=1 on the two minors 2bA and 2AB. At any odd prime, divisibility forces p|A and then p|B: with a≡−1, the conditions are (b−1)(b+1)=0 and b(b+1)=0. When both A and B are divisible, T=A+B−2 is a unit and the valuation of that gcd is exactly min(v_p(A),v_p(B)).

At 2, if A,B have different parity, T is odd and the gcd is odd. If both are odd, T and b are even, while 2A gives valuation one. If both are even, b is a unit. Unequal valuations make A+B have their minimum valuation, and every minor has at least that valuation. Equal valuations r≥1 give v_2(T)=1 and v_2(A+B)≥r+1, so the gcd has valuation r+1. This proves the stated g. For equal stars g=2(k+2) and the two last factors combine with the repeated block factors to give the invariant-factor list at the top.

For d independent abstract star payments the same split reduces the full Laplacian to tensor sums of the 3×3 blocks and scalar shifts: a block with j distinguished coordinates has size 3^j, independent of the number of leaves. This is an integral reduction, not a claim that a d-port tensor seam realizes all those payments or moves.

## Exact replay

Direct modular elimination of the grounded physical Cartesian-product Laplacians checks the formula at eight primes and every 2≤k≤l≤10 (360 tests). Grounding deletes the one free global generator.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a, v=(n,p)=>n%p?0:1+v(n/p,p);
function expected(k,l){
 const A=k+2,B=l+2,C=k+l+2,G=gcd(A,B)*(v(A,2)===v(B,2)?2:1);
 return [...Array((k-2)*(l-2)).fill(2),...Array(l-2).fill(2*A),...Array(k-2).fill(2*B),G,2*A*B*C/G];
}
function graph(k,l){
 const side=(a,i,j)=>i===j?(i===0?a:1):+(i===0||j===0)*-1;
 const n=(k+1)*(l+1)-1;
 return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
   const a=i/(l+1)|0,b=i%(l+1),c=j/(l+1)|0,d=j%(l+1);
   return +(b===d)*side(k,a,c)+ +(a===c)*side(l,b,d);
 }));
}
function smith(A0,p,K){
 const m=p**K,mod=x=>(x%m+m)%m, A=A0.map(r=>Int32Array.from(r,mod)),N=A.length,out=[];
 const inv=(n)=>{let a=n,b=m,x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1)throw Error('unit');return mod(x);};
 for(let r=0;r<N;r++){
  let v0=K,I=-1,J=-1;
  find:for(let i=r;i<N;i++)for(let j=r;j<N;j++)if(A[i][j]){
   const w=v(A[i][j],p);if(w<v0){v0=w;I=i;J=j;if(!w)break find;}
  }
  if(I<0){out.push(...Array(N-r).fill(K));break;}
  [A[I],A[r]]=[A[r],A[I]];for(const a of A)[a[J],a[r]]=[a[r],a[J]];
  const d=p**v0,u=inv(A[r][r]/d);
  for(let i=r+1;i<N;i++)if(A[i][r]){
   const q=mod(A[i][r]/d*u);
   for(let j=r;j<N;j++)A[i][j]=mod(A[i][j]-q*A[r][j]);
  }
  out.push(v0);
 }
 return out.filter(Boolean);
}
let checked=0;
for(let k=2;k<=10;k++)for(let l=k;l<=10;l++){
 const A=graph(k,l),G=expected(k,l);
 for(const p of [2,3,5,7,11,13,17,19]){
  const a=smith(A,p,p===2?12:p<=5?7:4),q=G.map(n=>v(n,p)).filter(Boolean).sort((a,b)=>a-b);
  if(a.join()!==q.join())throw Error(JSON.stringify({k,l,p,a,q}));
  checked++;
 }
}
console.log({checked,star2:expected(2,2),star4:expected(4,4),unequal:expected(4,8)});
```
