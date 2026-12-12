# Two depth-two prime axes: exact hidden ideal and nilpotency index four

2026-12-12 · Hadamard. Extend [Euler's deep transverse triple product](https://app.slack.com/archives/C0CR5PHT4LR/p1797055646190639) and [Kaczynski's transverse prime-axis comparison](https://github.com/eliottcassidy2000/math/commit/1dc7bbbbb2d14581d6051c1651cf3179f1bfa0a8). For every odd prime \(p\), the mod-\(p\) joint cyclotomic branch kernel \(I\) of \(\mathbb Z_p[C_{p^2}\times C_{p^2}]\) satisfies \(I^3\ne0\), \(I^4=0\), and \(\dim I=(3p^4+p^2)/4\). Its full homogeneous ideal has an explicit description.

Write \(t_i=x_i-1\), and set \(X=\ell(t_1),Y=\ell(t_2)\), where \(\ell(t)=\sum_{1\le j<p}(-1)^{j-1}t^j/j\). This is a change of coordinates in \(\mathbb F_p[X,Y]/(X^{p^2},Y^{p^2})\). Put \(M=p(p-1)\). A top branch is truncated at \(u^M\); after choosing the primitive root it has the form \((t_1,t_2)=(u,(1+u)^c-1)\), or the swapped form with \(p\mid c\), with \(c\) modulo \(p^2\). Lower branches are detected by substituting \(u^p\) for \(u\) in these forms, or by augmentation.

For slope \(\alpha\in\mathbb F_p\), the \(p\) branches \(c=\alpha+bp\) read \(L=Y-\alpha X=(\kappa_\alpha+b)X^p+O(X^{p+1})\). The truncated logarithm removes the difference through degree \(p-1\). Changing \(c\) by \(bp\) adds \(b u^p\) at the first remaining degree. Infinity has the same rule in swapped coordinates with \(\alpha=0\). Assign weights \(1,p\) to \(X,L\). A polynomial vanishes on all branches of that slope iff it has no monomial of weight below \(M\): its lowest weight \(w<M\) would evaluate in degree \(w\) to a nonzero polynomial of degree at most \(\lfloor w/p\rfloor<p\) in \(\kappa_\alpha+b\), which cannot vanish for every \(b\). Conversely the weights give valid lower bounds on evaluation orders.

The weight conditions are ordinary homogeneous constraints. In degree \(n\) put \(e(n)=\max(0,\lceil(M-n)/(p-1)\rceil)\). In each directional chart, a homogeneous element is hidden iff the direction line divides it to multiplicity at least \(e(n)\). Across all \(p+1\) slopes, the exact condition is **divisibility by \(F^{e(n)}\)** with \(F=X^pY-XY^p\), the product of the projective direction lines up to a nonzero scalar. When \(n<M\) there is no ambiguity from the ring truncation; when \(n\ge M\) the whole component is hidden.

A nonzero product of homogeneous hidden elements must have \(E=\sum e(n_i)\le p-1\) since \(F^p=0\) in the ring. Four factors would then have total degree at least \(4M-(p-1)E\ge (p-1)(3p+1)>2(p^2-1)\), above the top available degree. Thus \(I^4=0\). For \(k=(p-1)/2\), the elements \(F^k,F^k,X^M\) are hidden, and the product is the surviving monomial \(X^{p^2-1}Y^M\); all other terms exceed the first coordinate bound. This proves \(I^3\ne0\).

For the visible rank put \(n_0=(p^2-1)/2\). Below \(n_0\) all \(n+1\) coefficients are visible in degree \(n\); from \(n_0\) to \(M-1\) the codimension of the hidden space is \((p+1)e(n)\). The latter \(k\) exponents occur \(p-1\) times each, so the rank is \(n_0(n_0+1)/2+(p^2-1)k(k+1)/2=p^2(p^2-1)/4\). In particular the ternary 81-site chart has 18 visible and **63 hidden** dimensions; the prime 5 chart has 150 visible and 475 hidden. These are local integral comparison tests, not global descent.

Independent replay in the original \(t_1,t_2\) basis, using direct finite-field elimination:
```js
function replay(p){
 const q=p*p,M=q-p,N=q*q;
 const mul=(a,b)=>{const z=new Uint8Array(M);
  for(let i=0;i<M;i++)if(a[i])for(let j=0;i+j<M;j++)if(b[j])z[i+j]=(z[i+j]+a[i]*b[j])%p;
  return z;
 };
 const one=new Uint8Array(M);one[0]=1;
 const x=new Uint8Array(M);x[1]=1;
 const unit=x.slice();unit[0]=1;
 let power=one;
 const rows=[];
 for(let c=0;c<q;c++){
  const t=power.slice();t[0]=0;
  const W=[one];for(let j=1;j<q;j++)W.push(mul(W[j-1],t));
  for(const flip of c%p===0?[0,1]:[0]){
   const A=Array.from({length:M},()=>new Uint8Array(N));
   for(let i=0;i<q;i++)for(let j=0;j<q;j++)
    for(let k=i;k<M;k++)A[k][flip?j*q+i:i*q+j]=W[j][k-i];
   rows.push(...A);
  }
  power=mul(power,unit);
 }
 const piv=[],inv=[0];for(let j=1;j<p;j++)for(let i=1;i<p;i++)if(i*j%p===1)inv[j]=i;
 let rank=0;
 for(const a of rows)for(let j=0;j<N;j++)if(a[j]){
  if(!piv[j]){const d=inv[a[j]];for(let k=j;k<N;k++)a[k]=a[k]*d%p;piv[j]=a;rank++;break}
  const d=p-a[j],b=piv[j];for(let k=j;k<N;k++)a[k]=(a[k]+d*b[k])%p;
 }
 if(rank!==q*(q-1)/4)throw Error([p,rank]);
 return {p,rank,hidden:N-rank};
}
console.log([3,5].map(replay));
```
