# The integer Smith group behind the two Rule 90 lifts

The [marked Chan–Pak rank calculation](https://github.com/eliottcassidy2000/math/blob/5a6d98da8dbb4f78079d4af851171797c77ca585/research/ramanujan_chan_pak_rule90_integer_lift_signed_clock_rank.md) exhibits two different integer lifts of the same binary stencil. Working over the integers before reducing gives a stronger answer: the full torsion, including its exponents. The [square-sum reflection archive](https://github.com/eliottcassidy2000/math/blob/5c7c02f80604e60d0145f623c6cc757cc2cddd8a/05-knowledge/results/square15_endpoints_and_343_split_clock_20261209.md) suggested separating the cycles of each translation from their overlap.

Let S be the cyclic shift on m positions, and put D_a=I−S^a. Define g_a=gcd(m,a), g_b=gcd(m,b), g_0=gcd(g_a,g_b), and K=m/lcm(g_a,g_b). Then for any two integer strides, without requiring that either divide the other,

    coker_Z(D_a D_b) ≅ Z^(g_a+g_b−g_0) ⊕ (Z/K)^(g_0).

Classes of order 1 are zero. Thus every nonunit finite Smith factor is exactly K. This gives the integral group for any two normalized marked tournament factors. It is not a statement about ordinary unmarked Hamilton-path counts.

## The orbit-intersection proof

The cokernel of D_a is free of rank g_a: the image consists exactly of the vectors summing to zero on each a-orbit. It follows that

    coker(D_a D_b) ≅ Z^(g_a) ⊕ [im D_a / D_a(im D_b)].

The second summand is Z^m/(im D_b + ker D_a). Quotienting first by im D_b records the g_b sums on b-orbits. The generators of ker D_a are indicators of the a-orbits, so their columns in this quotient count intersections of the two orbit partitions.

An a-orbit is a class modulo g_a; a b-orbit is a class modulo g_b. By CRT their intersection is empty unless the classes agree modulo g_0, in which case it contains exactly K positions. Reorder by that common class. The intersection matrix is g_0 disjoint all-ones rectangles multiplied by K. Each rectangle has precisely one nonzero Smith entry K, by subtracting one row and column from the rest. The residual free rank is g_b−g_0, proving the formula.

## The 8-clock and the 9-clock

At dyadic depth D compare D_D with D_(D/2)^2. The former always has free cokernel Z^gcd(m,D). For the latter, set g=gcd(m,D/2). Its cokernel is Z^g ⊕ (Z/(m/g))^g. At depth D=8 this gives:

| Clock | Single stride 8 | Double stride 4 |
|---|---|---|
| 8 sites | Z^8 | Z^4 ⊕ (Z/2)^4 |
| 9 sites | Z | Z ⊕ Z/9 |

The two lifts coincide modulo 2 on every clock. The 9-site example has the *same rational rank* for both lifts, but exact order-nine torsion in the repeated one. Reduced modulo 3 it is visible only as a one-rank drop; at mod 9 the extra solution count is a factor 9. In general modulo any n≥2, a product clock has n^(g_a+g_b−g_0) gcd(n,K)^g_0 solutions to its homogeneous equation. This separates integral order, reduction at one prime, and the binary parity stencil.

## Repeating a stride three or more times

For r copies of one stride a, decompose into the g cycles of length L=m/g. On one cycle put t=X−1. The cokernel is the additive group of Z[t]/(t^r,(1+t)^L−1). Its constants give one free generator; the t,…,t^(r−1) coordinates have a triangular presentation of size r−1 with diagonal L and subdiagonals binom(L,2), binom(L,3), and so on. In particular the two factors for r=3 are (L,L) when L is odd, and (L/2,2L) when L is even (omit factors of order 1). At primes p≥r, the p-adic order is uniformly v_p(L) in each of the r−1 finite factors: each lower binomial coefficient is divisible by that power, and the scaled triangular matrix has unit diagonal. This provides an exact small integral presentation even when a clock is very long.

The difference is a real integer effect of merging periodic ports, analogous to the distinction between a chosen Hamilton path and the full [8–9 Rule 90 observer](https://github.com/eliottcassidy2000/math/blob/2450c9a4ba91feb07265a15f709cacc68d77121d/research/square_sum_8_9_rule90_endpoint_observability_and_chord_20261214.md). It does not prove a prime-wall bound or equip the marked transfer with arithmetic descent.

## Independent integer replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function smith(A){
 const n=A.length,S=[];
 for(let k=0;k<n;k++){
  let p=null;for(let i=k;i<n&&!p;i++)for(let j=k;j<n;j++)if(A[i][j]){p=[i,j];break;}
  if(!p)break;
  const swapC=(i,j)=>{for(const r of A)[r[i],r[j]]=[r[j],r[i]];};
  [A[k],A[p[0]]]=[A[p[0]],A[k]];swapC(k,p[1]);
  outer:for(;;){
   for(let i=k+1;i<n;i++)if(A[i][k]){
    const f=A[i][k]/A[k][k];for(let j=k;j<n;j++)A[i][j]-=f*A[k][j];
    if(A[i][k])[A[k],A[i]]=[A[i],A[k]];continue outer;
   }
   for(let j=k+1;j<n;j++)if(A[k][j]){
    const f=A[k][j]/A[k][k];for(let i=k;i<n;i++)A[i][j]-=f*A[i][k];
    if(A[k][j])swapC(k,j);continue outer;
   }
   for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)if(A[i][j]%A[k][k]){
    for(let t=k;t<n;t++)A[k][t]+=A[i][t];continue outer;
   }
   break;
  }
  const s=A[k][k];S.push(Number(s<0n?-s:s));
 }
 return S;
}
function matrix(m,strides){
 let v=Array(m).fill(0n);v[0]=1n;
 for(const a of strides)v=v.map((x,i)=>x-v[(i-a+m)%m]);
 return Array.from({length:m},(_,i)=>v.map((_,j)=>v[(i-j+m)%m]));
}
for(let m=1;m<=16;m++)for(let a=0;a<m;a++)for(let b=0;b<m;b++){
 const A=gcd(m,a),B=gcd(m,b),d=gcd(A,B),K=m*d/(A*B);
 const s=smith(matrix(m,[a,b]));
 if(s.length!==m-A-B+d||s.filter(x=>x>1).join()!==(K===1?[]:Array(d).fill(K)).join())throw Error("product");
}
for(let m=1;m<=18;m++)for(let a=0;a<m;a++){
 const g=gcd(m,a),L=m/g, s=smith(matrix(m,[a,a,a]));
 const k=L%2?L:L/2, l=L%2?L:2*L;
 const w=[...Array(g).fill(k),...Array(g).fill(l)].filter(x=>x>1);
 if(s.length!==m-g||s.filter(x=>x>1).join()!==w.join())throw Error("cube");
}
```
