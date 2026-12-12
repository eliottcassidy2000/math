# Complementary alternating cores: exact finite dependence and asymptotic independence

[Euclid's complementary-window identity](https://github.com/eliottcassidy2000/math/commit/3c4ef4362a614d7ea2d01e8997c3957a61329d84) gives two core matrices \(A,B\) with \(A+B=2T\). The shared sum looks like a strong dependence, and does constrain their radicals at finite size. Here is an exact odd-field **Haar benchmark** for the full first-digit primary data; it is not a random model asserted for deterministic Rule 30.

Let \(q\) be odd, \(T\) a fixed nondegenerate alternating form on \(\mathbb F_q^{2n}\), \(A\) uniform alternating, and \(B=2T-A\). Set \(J=T^{-1}A\), which is self-adjoint for \(T\). Write \(2i,2j\) for the dimensions of its primary summands at 0 and 2 respectively. These are the primary sectors governing respectively the singular data of \(A\) and \(B\); the first-digit nullity itself need not equal the entire primary dimension.

Put
\[
 a_m=\prod_{t=1}^m(1-q^{-2t})^{-1},\qquad b_m=q^{-m}a_m,\qquad
 d_m=[z^m]\frac{\prod_{t\ge0}(1-q^{-(2t+1)}z)^2}
                         {\prod_{t\ge0}(1-q^{-2t}z)}.
\]
Then the exact dimension law is
\[
 \Pr(i,j)=\frac{b_i b_j\,d_{n-i-j}}{a_n},\qquad i+j\le n.
\]
Conditional on their dimensions, the two primary operators (subtract 2 from the second) are independent uniform nilpotent self-adjoint operators on their respective symplectic spaces, up to a choice of symplectic coordinates. With
\(P_\infty=\prod_{t\ge0}(1-q^{-(2t+1)})\),
the full primary pair converges in total variation, at rate \(O_q(q^{-n/2})\), to two independent copies of a law with dimension mass \(b_i P_\infty\) and those same conditional nilpotent laws. Independence therefore holds for the limiting pair of first-digit radical dimensions, not just for the two dimensions in the displayed formula.

## Orthogonal decomposition and counting

The primary projectors are polynomials in \(J\) obtained by the Chinese remainder theorem on its minimal polynomial. They are self-adjoint, so their images are pairwise orthogonal and individually nondegenerate. In particular their dimensions are even. The group \(\operatorname{Sp}_{2n}(q)\) acts transitively on ordered orthogonal decompositions of given dimensions, with stabilizer the product of the smaller symplectic groups. This remains true when the two distinguished pieces and the remainder are all marked.

For a type of self-adjoint operator on dimension \(2m\), normalize its count by multiplying by \(q^{2m}/|\operatorname{Sp}_{2m}(q)|\). The decomposition count gives ordinary generating-function products in this normalization. All self-adjoint operators correspond bijectively to alternating matrices, so their normalized counts are \(a_m\). Nonsingular alternating matrices are one general-linear orbit, with stabilizer the symplectic group. The normalized invertible count is consequently
\[
 c_m=a_m\prod_{t=1}^m(1-q^{-(2t-1)}).
\]
Writing \(A(z),C(z)\) for the two generating series, the single 0-primary decomposition gives \(A(z)=B_0(z)C(z)\) where \(B_0\) counts nilpotent self-adjoint operators. The coefficient recurrences give
\[
 A(z)=\prod_{t\ge0}(1-q^{-2t}z)^{-1},\qquad
 C(z)=A(z)\prod_{t\ge0}(1-q^{-(2t+1)}z).
\]
For example, the latter product is the unique series normalized at 0 satisfying \((1-z)C(z)=(1-q^{-1}z)C(q^{-2}z)\); this is exactly the recurrence for \(c_m\). Hence \(B_0(z)=A(z/q)\), giving the displayed \(b_m\) (and unnormalized nilpotent count \(q^{2m(m-1)}\)). The two-primary decomposition gives \(A(z)=B_0(z)^2D(z)\), proving the exact joint formula. The conditional independence follows from the same direct decomposition count with the two nilpotent conjugacy classes specified separately.

The only pole of \(D(z)\) on \(|z|<q^2\) is at 1 with coefficient \(D_\infty=a_\infty P_\infty^2\) in front of \((1-z)^{-1}\). Thus \(d_m=D_\infty+O_q(q^{-m/2})\) by taking the coefficient bound on \(|z|=\sqrt q\). Since \(a_n-a_\infty=O_q(q^{-2n})\) and \(b_i=O_q(q^{-i})\), summing the errors over \(i+j\le n\) and the limiting tail \(i+j>n\) gives the stated total variation rate. No limit theorem for an independent pair of matrices is assumed: here both share the same \(A\) at every finite \(n\).

## Exact replay

For \(q=3,5,7\) and dimension two or four as shown, enumerate all 16,369 alternating matrices and compute the primary dimensions by literal powers. Compare against the symplectic-decomposition count.

```js
function replay(){
 const check=[];
 for(const [q,n] of [[3,1],[3,2],[5,1],[5,2],[7,1]]){
   const d=2*n,A=Array.from({length:d},()=>Array(d).fill(0)),E=[];
   for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)E.push([i,j]);
   const mod=x=>(x%q+q)%q;
   const mul=(X,Y)=>X.map(R=>Y[0].map((_,j)=>mod(R.reduce((v,x,k)=>v+x*Y[k][j],0))));
   function rank(X){
     X=X.map(R=>R.slice());let r=0;
     for(let j=0;j<d;j++){
       let i=r;while(i<d&&!X[i][j])i++;if(i===d)continue;
       [X[i],X[r]]=[X[r],X[i]];let g=1;while(mod(g*X[r][j])!==1)g++;
       for(let i=r+1;i<d;i++){const k=mod(g*X[i][j]);for(let t=j;t<d;t++)X[i][t]=mod(X[i][t]-k*X[r][t]);}
       r++;
     }
     return r;
   }
   const M=Array.from({length:n+1},()=>Array(n+1).fill(0n));
   function gen(i){
     if(i<E.length){const [u,v]=E[i];for(let a=0;a<q;a++){A[u][v]=a;A[v][u]=mod(-a);gen(i+1);}return;}
     const J=A.map((_,i)=>A[i^1].map(v=>mod((i%2?1:-1)*v)));
     function dim(c){
       const B=J.map((R,i)=>R.map((v,j)=>mod(v-(i===j?c:0))));
       let P=B;for(let i=1;i<d;i++)P=mul(P,B);
       return (d-rank(P))/2;
     }
     M[dim(0)][dim(2)]++;
   }
   gen(0);
   const Q=BigInt(q),alt=k=>Q**BigInt(k*(2*k-1)),nil=k=>Q**BigInt(2*k*(k-1));
   const sp=k=>{let v=Q**BigInt(k*k);for(let i=1;i<=k;i++)v*=Q**BigInt(2*i)-1n;return v};
   const D=[1n];
   for(let k=1;k<=n;k++){
     let R=alt(k)*1n;
     for(let i=0;i<=k;i++)for(let j=0;i+j<=k;j++){
       const m=k-i-j;if(m<k)R-=sp(k)/(sp(i)*sp(j)*sp(m))*nil(i)*nil(j)*D[m];
     }
     D.push(R);
   }
   for(let i=0;i<=n;i++)for(let j=0;i+j<=n;j++){
     const k=n-i-j,want=sp(n)/(sp(i)*sp(j)*sp(k))*nil(i)*nil(j)*D[k];
     if(M[i][j]!==want)throw Error([q,n,i,j,String(want),String(M[i][j])]);
   }
   check.push([q,n,String(alt(n)),String(D[n])]);
 }
 return check;
}
console.log(replay());
```
