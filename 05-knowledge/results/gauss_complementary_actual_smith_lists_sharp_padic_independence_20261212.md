# Complementary Smith lists forget dependence faster than their primary frames

[The finite-field primary-sector count](https://github.com/eliottcassidy2000/math/commit/f424e5c60661c6ee40d3f853f94d22f156f2ed85) retains the sizes of the whole primary blocks, and [Euler's integral lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797055764128379) gives their sharp marked-frame dependence. The **actual Smith lists** forget the sizes of the whole primary sectors. This changes the answer: the marked rate is \(\Theta(nq^{-n})\), whereas dependence between the Smith lists themselves is exactly of order \(q^{-2n}\), with the following leading constant.

Let the residue field of \(\mathcal O\) have odd size \(q\), let \(T\) be unimodular alternating of size \(2n\), and sample a Haar alternating matrix \(A\) over \(\mathcal O\). Put \(B=2T-A\), and retain the two paired Smith lists \(S_A,S_B\), at any common precision \(h\ge1\) or in full. Write
\(P_\infty=\prod_{t\ge0}(1-q^{-(2t+1)})\).
For total variation distance from the **product of the two finite-\(n\) marginals**,
\[
 \operatorname{TV}\bigl(\mathcal L(S_A,S_B),\mathcal L(S_A)\otimes\mathcal L(S_B)\bigr)
 = \frac{2q^2P_\infty^2}{q^2-1}\,q^{-2n}+O_q(q^{-3n}).
\]
The precision may grow arbitrarily: in fact the left side for *every* precision equals the dependence distance for the two mod-uniformizer radical dimensions. This is a Haar benchmark, not a sampling claim about deterministic Rule 30.

## Hensel separation and the sufficient statistic

Let \(J=T^{-1}A\). The residual 0-primary and 2-primary blocks and the rest split orthogonally. This split has a unique invariant orthogonal lift for each \(J\): lift the coprime spectral projectors, or at each digit eliminate the off-diagonal block by a congruence-identity symplectic Cayley transform. The Sylvester map \(X\mapsto J_iX-XJ_j\) is invertible between different residual sectors, since an intertwiner must vanish by Bézout; the skew-adjoint partner block gives the same solution. For any one lifted decomposition, transport by a symplectic basis congruent to the chosen residual basis. Its possible block diagonals are then exactly the product of all lifts of the residual self-adjoint blocks. The number is independent of the chosen decomposition, so under counting Haar lifts the blocks are conditionally independent and uniform in these frames.

On the 0-sector only \(A\) can have nonunit factors, and on the 2-sector only \(B\) can. Given a fixed residual alternating block with radical dimension \(2k\), ordinary integral elimination of its residual unit pairs leaves the uniformizer times a Haar alternating matrix of size \(2k\). Indeed write the paired complement's block as \(\pi W\) and its coupling to the unit block as \(\pi V\); its Schur correction is a translation by a function of \(V\) and the unit block, independently of the uniform \(W\). Thus the conditional Smith channels for the two sectors depend only on their mod-\(\pi\) radical half-dimensions \(k,l\), and these channels are independent given \(k,l\). Conversely each Smith list reveals its own \(k\) or \(l\). Joining independent channels can only decrease TV, and projecting back to \(k,l\) gives the reverse inequality. Therefore the exact TV is the same at every precision.

## A cancellation special to nullities

Let \(t=q^{-2}\), \(E_k=\prod_{j=1}^k(1-t^j)\), \(a_n=1/E_n\), and \(A(z)=\prod_{j\ge0}(1-t^j z)^{-1}\). Define
\[
 C_k=q^{-2k^2+k}/E_k,\qquad
 U_k(z)=C_k z^k\prod_{j\ge k}(1-q^{-(2j+1)}z),\qquad
 \mu_k=U_k(1).
\]
The normalized count for one radical half-dimension \(k\) has generating series \(A(z)U_k(z)\). To derive it, choose the \(2k\)-dimensional radical and then a nonsingular form on its quotient. With \(n=k+m\) the normalized count is
\(C_k (q^{-(2k+1)};t)_m/(t;t)_m\), using \((x;t)_m=\prod_{i=0}^{m-1}(1-x t^i)\). The displayed series follows from the coefficient recurrence for this quotient of products.

With \(O(z)=\prod_{j\ge0}(1-q^{-(2j+1)}z)\), the normalized invertible series is \(A(z)O(z)\). Removing the invertible complement, the nilpotent sector of radical half-dimension \(k\) has series \(U_k(z)/O(z)\). Multiply two such marked sectors by the complementary series \(A(z)O(z)^2\) from the primary count. The factors cancel, giving the exact joint law
\[
 \Pr_n(k,l)=\frac{[z^n] A(z)U_k(z)U_l(z)}{a_n},\qquad
 \mu_{n,k}=\frac{[z^n] A(z)U_k(z)}{a_n}.
\]
The cancellation removes the slower summation tail from the unobserved primary dimensions.

For any fixed \(\rho\) with \(q^2<\rho<q^4\), extract the poles at 1 and \(q^2\) and bound the remaining coefficient on \(|z|=\rho\). The relevant pole multipliers of \(A\) are \(a_\infty\) and \(a_\infty/(1-q^2)\), where \(a_\infty=\lim a_n\). Moreover
\[
       \frac{U_k(q^2)}{U_k(1)}=q^{2k}-q=:r_k
\]
by telescoping the product. The error bounds are summable over \(k,l\), since \(\sup_{|z|\le\rho}|U_k(z)|=O_{q,\rho}(C_k\rho^k)\). Expanding the quotient by \(a_n\) and subtracting its two finite marginal factors, the joint-minus-product array is
\[
 \frac{q^{-2n}}{1-q^2}\,\mu_k\mu_l(r_k-1)(r_l-1)
       + O_{\ell^1,q}(q^{-3n})
\]
(take \(\rho=q^3\)). From the single-marginal expansion and normalization, \(\sum_k\mu_k(r_k-1)=0\). At \(k=0\), \(r_k-1=-q\); for \(k\ge1\) it is positive. Hence \(\sum_k \mu_k|r_k-1|=2q\mu_0=2qP_\infty\). Half the \(\ell^1\) norm gives the stated constant.

## Replay

The first part exhausts 532,170 lifts in the split 4-dimensional ternary fiber at moduli 9 and 27, checking the joint Schur residues exactly. The second part is a numerical illustration of the analytic rate, not a finite-certification claim.

```js
function audit(){
 const P=3;let fiberChecks=0;
 for(const M of [9,27]){
   const m=M/P,ans=Array(m*m).fill(0),B=Array.from({length:m},(_,i)=>P*i),
         mod=x=>(x%M+M)%M,inv=new Map();
   for(const x of B.map(v=>v+2)){let b=1;while(mod(x*b)!==1)b++;inv.set(x,b);}
   for(const a of B)for(const f0 of B)for(const b of B)for(const c of B)for(const d of B)for(const e of B){
     const f=f0+2,g=mod(2-a),u=cd(c,d)-cd(b,e);
     const ra=mod(a+u*inv.get(f))/P, rb=mod(2-f+u*inv.get(g))/P;
     if(!Number.isInteger(ra)||!Number.isInteger(rb))throw Error('precision');
     ans[ra*m+rb]++;fiberChecks++;
   }
   if(ans.some(x=>x!==m**4))throw Error('dependence');
 }
 function cd(a,b){return a*b}
 const q=3,a=[1],O=[1],mu=[1],D=[];
 for(let n=1;n<=16;n++){
   a[n]=a[n-1]/(1-q**(-2*n));
   O[n]=O[n-1]*(1-q**(1-2*n));
   mu[n]=q**(-2*n*n+n)*a[n];
 }
 let p0=1;for(let n=0;n<30;n++)p0*=1-q**(-2*n-1);
 const F=(n,k)=>k>n?0:q**(-2*k*k+k)*O[n]*a[n-k]*a[k]/O[k]/a[n];
 const conv=(a,b)=>a.map((_,i)=>a.slice(0,i+1).reduce((s,x,j)=>s+x*b[i-j],0));
 const p=[1,...Array(16).fill(0)];
 for(let t=0;t<35;t++){
   const x=q**(-2*t-1);
   for(let k=16;k>=1;k--)p[k]-=x*p[k-1];
 }
 const c=conv(a,conv(p,p));
 const ratios=[];
 for(let n=1;n<=12;n++){
   let z=0,TV=0;
   for(let k=0;k<=n;k++)for(let l=0;l<=n;l++){
     let x;
     if(k+l>n)x=0;else{
       let u=[1,...Array(n-k-l).fill(0)];
       for(let t=k;t<k+35;t++){const x=q**(-2*t-1);for(let r=u.length-1;r>0;r--)u[r]-=x*u[r-1];}
       for(let t=l;t<l+35;t++){const x=q**(-2*t-1);for(let r=u.length-1;r>0;r--)u[r]-=x*u[r-1];}
       x=mu[k]*mu[l]*u.reduce((s,v,i)=>s+v*a[n-k-l-i],0)/a[n];
     }
     z+=x;TV+=Math.abs(x-F(n,k)*F(n,l))/2;
   }
   if(Math.abs(z-1)>1e-11)throw Error('mass');
   if(n<=9)ratios.push(TV*q**(2*n));
 }
 return {fiberChecks,ratios,leading:2*q*q*p0*p0/(q*q-1)};
}
console.log(audit());
```
