# Local Smith exponents of normalized Pascal carries at odd primes

For odd $p$ let $q=p^d$ and specialize the normalized Pascal carry matrix at a point $c\in\mathbb F_p$. Define $\gamma=1$ at $0,-1$, and $\gamma=2$ at every other $c$. If $\operatorname{rev}_d(k)$ reverses the $d$ base-$p$ digits of $k$, including zero padding, then the local Smith exponents are the **sorted multiset**
$$
\left\{\left\lfloor\frac{k+((\gamma-1)p+\gamma)\operatorname{rev}_d(k)/q}{p+1}\right\rfloor:\ 0\le k<q\right\}.
$$
At $0,-1$ this is simply $\lfloor k/(p+1)\rfloor$. At the other points the digit reversal can move a column across the next layer. For example at $p=3,d=2$ the exponents at $0,-1$ are $(0,0,0,0,1,1,1,1,2)$, while those at $1$ are $(0,0,0,1,1,1,2,2,2)$. An exponent $e$ contributes $\max(H-e,0)$ to the image dimension over the residue field after retaining $H$ local digits.

## Inseparable local coordinates

Use the normalized odd-prime residue at stage $b$ from [the determinant computation](https://github.com/eliottcassidy2000/math/commit/60e9ee0241a4c2fead024e027d9281a5308b8a72):
$$R_b=L_p(U)(V^p-V)^{E_b},\quad U=x^{p^{d-b-1}},\quad V=U^p,\quad E_b=(p^{2b}-1)/(p+1),$$
up to a nonzero scalar. Here $L_p$ is the divided binomial interior, and its derivative has simple zeros precisely at $c\ne 0,-1$ in $\mathbb F_p$. Thus $L_p(x)-L_p(c)$ has order $\gamma$ in $x-c$. After a harmless finite extension of the coefficient field, write $L_p(x)-L_p(c)=s^\gamma$ with $s$ a uniformizer. For $\gamma=2$, extract a square root of the leading unit as a formal series; $p$ is odd. Extending the coefficient field or completing the local ring preserves the Smith valuations. Also $s^q$ is a uniformizer of the base, differing from $Z-c=(x-c)^q$ by a unit.

In the stage coordinate $u=s^{p^{d-b-1}}$, the read has the shape
$$R_b=(L_p(c)+u^\gamma)\,u^{pE_b} V_b(u^p),$$
where $V_b$ is a unit series. This follows because $V^p-V$ has order one in $u^p$ and is itself a series in $u^p$. We next show that the $L_p(c)$ term can be removed inside the earlier integral module, not just in the fraction field.

## Removing the lower term by a conductor argument

Inductively the earlier module is an algebra and has a basis with leading orders, in $t=u^p$, given by sums of the values
$$(pE_i+\gamma)p^{b-i-1},\quad i<b,$$
each taken with a digit between 0 and $p-1$. These orders meet all residue classes modulo $p^b$ exactly once, since $\gamma$ is a unit mod $p$ and the last active stage determines the lowest digit. The largest such order is
$$D_b=E_b+(\gamma-1)(p^b-1),$$
by summing the geometric recurrence $E_b=p^2E_{b-1}+p-1$. Any series of order at least $D_b-p^b+1$ belongs to this module: for each leading term pick the unique basis vector of that residue, multiply by a nonnegative power of the base uniformizer, subtract, and iterate in the complete module. In particular the earlier module contains $t^{E_b}\mathbb F[[t]]$, for both $\gamma=1$ and $\gamma=2$.

It follows that the constant part $L_p(c)u^{pE_b}V_b(u^p)$ is in the earlier module. Subtract it, preserving the digit-product span by triangular column changes over the earlier algebra. The resulting generator has order $pE_b+\gamma$ in $u$, and its $p$th power lies in the same earlier module (it is a series in $t$ of order at least $E_b$). This closes the algebra induction. At $b=0$ the earlier algebra is just the base, and the centered generator has $p$th power in the base as well.

In the full ring the new basis thus has distinct leading residues modulo $q$, and leading orders
$$M(k)=\sum_{i=0}^{d-1} k_i(pE_i+\gamma)p^{d-i-1}.$$
Divide each column by $(s^q)^{\lfloor M(k)/q\rfloor}$. After sorting their distinct residual leading orders, the normalized columns reduce to a triangular invertible matrix modulo $s^q$. Consequently the divided columns form an integral basis, so the original Smith exponents are precisely $\lfloor M(k)/q\rfloor$. Substituting the geometric formula for $E_i$ gives the stated digit-reversal expression.

The [binary Smith calculation](https://github.com/eliottcassidy2000/math/commit/ab7b453e9f9c1fedc30c3b0e7635fbf2a3ab7f18) supplied the leading-residue strategy; the odd-prime series need a conductor in place of literal monomial cleaning. [The exact exceptional ranks](https://github.com/eliottcassidy2000/math/commit/b5b01dfc3f9b58e4291093ceb2a3f37f1afd7567) are the first-layer check. [The eventual integral-overlap clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797065069993199) suggested measuring the entire lattice rather than only its eigenvalues or determinant. The replay builds the normalized stage polynomials and checks 116 image dimensions directly through depth two at $p=3,5,7$.

```js
function replay(){
let checks=0;
for(const p of [3,5,7])for(const d of [1,2])for(let c=0;c<p;c++){
 const q=p**d,g=(c===0||c===p-1)?1:2;
 const es=[];
 for(let k=0;k<q;k++){
  let j=k,rev=0;for(let b=0;b<d;b++){rev=p*rev+j%p;j=(j/p)|0;}
  es.push(Math.floor((k*q+((g-1)*p+g)*rev)/((p+1)*q)));
 }
 const inv=(x)=>{for(let i=1;i<p;i++)if(i*x%p===1)return i;throw Error('inverse');};
 for(let h=1;h<=Math.max(...es)+1;h++){
  const N=h*q,one=Uint8Array.from({length:N},(_,j)=>+(j===0));
  const mul=(u,v)=>{const a=new Uint8Array(N);for(let i=0;i<N;i++)if(u[i])for(let j=0;i+j<N;j++)if(v[j])a[i+j]=(a[i+j]+u[i]*v[j])%p;return a;};
  const stages=[];
  for(let b=0;b<d;b++){
   const U=one.map(x=>c*x),f=p**(d-b-1);if(f<N)U[f]=1;
   const L=new Uint8Array(N);let A=one;
   for(let j=1;j<p;j++){A=mul(A,U);for(let z=0;z<N;z++)L[z]=(L[z]+(j%2?1:p-1)*inv(j)*A[z])%p;}
   const V=new Uint8Array(N);if(f*p<N)V[f*p]=p-1;if(f*p*p<N)V[f*p*p]=1;
   let R=L;for(let z=0;z<(p**(2*b)-1)/(p+1);z++)R=mul(R,V);
   const tab=[one];for(let j=1;j<p;j++)tab.push(mul(tab.at(-1),R));stages.push(tab);
  }
  const piv=Array(N);let rank=0;
  for(let k=0;k<q;k++){
   let z=k,col=one;for(let b=0;b<d;b++){col=mul(col,stages[b][z%p]);z=(z/p)|0;}
   for(let s=0;s<h;s++){
    const A=new Uint8Array(N);A.set(col.slice(0,N-s*q),s*q);
    for(let j=0;j<N;j++)if(A[j]){
     if(!piv[j]){const m=inv(A[j]);for(let t=j;t<N;t++)A[t]=A[t]*m%p;piv[j]=A;rank++;break;}
     const m=(p-A[j])%p;for(let t=j;t<N;t++)A[t]=(A[t]+m*piv[j][t])%p;
    }
   }
  }
  if(rank!==es.reduce((z,e)=>z+Math.max(h-e,0),0))throw Error([p,d,c,h,rank]);
  checks++;
 }
}
return checks;
}
console.log(replay());
```
