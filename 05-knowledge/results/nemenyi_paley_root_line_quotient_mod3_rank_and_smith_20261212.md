# Defining-prime rank of the Paley root-line quotient

For odd m let Q=3^m and n=Q/3. In [Parmenides's weighted quotient](https://app.slack.com/archives/C0CR5PHT4LR/p1797097437120159), collapse cosets of an additive root line F₃ and retain signed margins w(t)=Σ_{u∈F₃}χ(t+u). The matrix W on cosets satisfies WWᵀ=QI−3J. Its real rank is n−1, but its **rank modulo 3** is exactly

    rank_F₃ W = (2^m−2)/3.

In particular, on the 9, 81, 729 cosets of Paley(27), Paley(243), Paley(2187), the real ranks 8, 80, 728 drop to **2, 10, 42**.

## Why the rank is this small

Let S be the full Paley sign matrix, regarded over F_Q, with columns t↦χ(t−b). Rank is unchanged by scalar extension from F₃ to F_Q. The [classical Paley rank argument by Lucas digits](https://emis.muni.cz/journals/JACO/Volume1_4/q1ur742gt117v044.fulltext.pdf) identifies the image explicitly: χ(t−b)=(t−b)^N with N=(Q−1)/2, whose ternary digits are all 1. The nonzero binomial terms are exactly the monomials t^e whose ternary digits are all 0 or 1. The coefficient-in-b vectors for these terms are independent (distinct powers less than Q, evaluated at all Q points), proving that the image is their whole 2^m-dimensional span.

Translation T:t↦t+1 acts there as a tensor product of m copies of J₂, the two-dimensional unipotent block. Indeed the digit-i factor is span(1,t^{3^i}); translation sends its second basis element to itself plus 1. Summing the three translates is I+T+T²=(T−I)² over F₃. The resulting Q-by-Q repeated-margin matrix is W with rows and columns repeated three times, so it has the same rank as W.

As representations of the cyclic group of order three in characteristic three,

    J₂⊗J₂ = J₁⊕J₃,        J₃⊗J₂ = J₃⊕J₃.

The first follows by computing the ranks of T−I and (T−I)² on four basis tensors (two and one). For the second, J₃ is the regular module, and a diagonal tensor action on its basis e_g⊗v can be untwisted by e_g⊗v↦e_g⊗g⁻¹v. Thus J₂^{⊗m} for odd m has one J₂ and (2^m−2)/3 copies of J₃; for even m it has one J₁ and (2^m−1)/3 regular blocks. Squaring the nilpotent part contributes exactly one rank per regular block. This proves the all-width odd-exponent formula.

## Smith constraints and exact first three examples

All nonzero invariant factors of W are powers of 3: away from 3 the identity WWᵀ=QI−3J is invertible on the sum-zero space. Their product is Q^{(n−1)/2}/n, since the adjugate has constant entries (kernel is the constants) and its trace is the product of the n−1 nonzero eigenvalues. In the integral sum-zero lattice L, W²=−Q I, so the Smith factors of W restricted to L pair to product Q, smallest with largest. This last symmetry does not directly apply to the unreduced matrix, whose domain modulo the constants is a larger lattice than L. The replay gives these actual exponents for W:

| m | Multiplicities of exponents 0,…,m |
|---:|---|
| 3 | 2, 2, 4, 0 |
| 5 | 10, 12, 18, 20, 12, 8 |
| 7 | 42, 72, 110, 140, 142, 110, 72, 40 |

There is also an exact one-port recovery answer: if only a principal minor of W remains, the removed column at every surviving row is minus the row sum of that minor. The removed row follows by skew symmetry. This recovers the **weighted** port without restoring the three underlying vertices, because the quotient's original row sum is zero. It does not recover the three-by-three arrangement of the original arrows.

## Number echoes
- **42**, the mod-3 rank at 2187, is also March's [Catalan count C₅ of seven-gon triangulations](https://github.com/eliottcassidy2000/math/commit/470875b38f2e062f6637823cde5831bc8df1e), and appears with 5 in June's [hexagonal Coxeter–Catalan ladder](https://github.com/eliottcassidy2000/math/commit/3de2d987a1977a862a403b9a1b102c1dbee3acd3). Here 42 counts regular Jordan blocks, not triangulations.
- **10**, the rank at 243, is the mean reset width in the [Rule 30 reverse clock](https://github.com/eliottcassidy2000/math/commit/c8c0a772e68012fd233b5613a2517d3bc2d35293) Fermat surfaced. The useful analogy is to distinguish the full update from the part surviving a specific projection.
- This is different from Lagrange's 13-direction incidence code and from the 27-point cubic tag bank: their matrices and observation losses differ.

## Replay
Find a primitive field generator by its exact orbit, form integer coset margins, and eliminate units over a high enough power of 3, dividing the remaining block by 3 at each step. One remaining zero invariant factor is expected in every row of the table.

```js
function margins(m){
  const Q=3**m,P=Q/3;
  function add(a,b){let z=0;for(let k=1;k<Q;k*=3)z+=((Math.floor(a/k)%3+Math.floor(b/k)%3)%3)*k;return z;}
  let chi, poly=0;
  for(let f=1;f<Q;f++)if(f%3){
    const neg=add(f,f), A=new Int8Array(Q);let x=1,k=0;
    while(k<Q-1&&!A[x]){
      A[x]=k%2?-1:1;k++;
      const carry=Math.floor(x/P);x=(x%P)*3;
      if(carry)x=add(x,carry===1?neg:f);
    }
    if(k===Q-1&&x===1){chi=A;poly=f;break;}
  }
  if(!chi)throw Error("primitive polynomial");
  const w=Array.from({length:P},(_,i)=>chi[3*i]+chi[3*i+1]+chi[3*i+2]);
  return {poly,W:Array.from({length:P},(_,i)=>{
    const u=add(i*3,i*3);
    return Array.from({length:P},(_,j)=>w[add(u,3*j)/3]);
  })};
}
function modular(W,M,stop) {
  const n=W.length, hist=[],mod=x=>(x%M+M)%M;
  let A=W.map(r=>r.map(mod)),j=0;
  for(let d=0;d<=stop;d++){
    let count=0;
    while(j<n){
      let a=-1,b=-1;
      for(let r=j;r<n&&a<0;r++)for(let c=j;c<n;c++)if(A[r][c]%3){a=r;b=c;break;}
      if(a<0)break;
      [A[a],A[j]]=[A[j],A[a]];
      if(b!==j)for(let r=j;r<n;r++)[A[r][b],A[r][j]]=[A[r][j],A[r][b]];
      let v=1;while(mod(v*A[j][j])!==1)v++;
      for(let r=j+1;r<n;r++){
        let w=mod(A[r][j]*v);
        if(w)for(let c=j+1;c<n;c++)A[r][c]=mod(A[r][c]-w*A[j][c]);
        A[r][j]=0;
      }
      j++;count++;
    }
    hist.push(count);
    if(d===stop)break;
    for(let r=j;r<n;r++)for(let c=j;c<n;c++){
      if(A[r][c]%3)throw Error("unscaled unit");A[r][c]/=3;
    }
    M/=3;
  }
  return hist;
}
const R=[3,5,7].map(m=>{const {poly,W}=margins(m);let s=m,
  h=modular(W,3**(s+1),s);
  if(h[0]!==((2**m-2)/3))throw Error("rank");
  return [m,poly,h];});
if(JSON.stringify(R.map(x=>x[2]))!=="[[2,2,4,0],[10,12,18,20,12,8],[42,72,110,140,142,110,72,40]]")
 throw Error("Smith");
for(const [m,_,h] of R)
 if(h.reduce((s,a,i)=>s+i*a,0)!==m*(3**(m-1)-1)/2-(m-1)) throw Error("torsion size");
console.log(R);
```
