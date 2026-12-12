# Full odd-prime Smith form of the normalized Pascal carry matrix

The [binary three-per-layer theorem](https://github.com/eliottcassidy2000/math/commit/ab7b453e9f9c1fedc30c3b0e7635fbf2a3ab7f18) extends to a two-type Smith law at every odd prime. Put $q=p^d$, and let $\operatorname{rev}_d(k)$ reverse the $d$ base-$p$ digits of $k$, including zeros. At a base residue $c\in\mathbb F_p$, the multiset of local Smith exponents, for $0\le k<q$, is
$$
 \left\lfloor\frac{k+\bigl((p+1)a-p\bigr)\operatorname{rev}_d(k)/q}{p+1}\right\rfloor,
 \qquad
 a=\begin{cases}1&c=0,-1,\\2&\text{otherwise}.\end{cases}
$$
Thus at $0,-1$ it is exactly $\lfloor k/(p+1)\rfloor$. At the other residues the bit-reversal correction changes the thickness counts. To obtain the global invariant factors, sort the exponent list for each type, then multiply the corresponding powers of $Z(Z+1)$ and $(Z^p-Z)/(Z(Z+1))$ at each index. There are [no other divisors](https://github.com/eliottcassidy2000/math/commit/60e9ee0241a4c2fead024e027d9281a5308b8a72).

## Complete local calculation

Complete at $T=Z-c$. The row module is $\mathbb F_p[[y]]$ over $\mathbb F_p[[T]]$, where $y=x-c$ and $T=y^q$. At stage $b$ let $m_b=q/p^{b+1}$, $U=c+y^{m_b}$, $V=U^p$, and $E_b=(p^{2b}-1)/(p+1)$. Up to nonzero scalar, the normalized generator from the determinant proof is
$$
 R_b=(V^p-V)^{E_b}L_p(U),\qquad
 L_p(U)=\sum_{j=1}^{p-1}(-1)^{j-1}U^j/j .
$$
Its centered generator,
$$
 G_b=(V^p-V)^{E_b}\bigl(L_p(U)-L_p(c)\bigr),
$$
has exact $y$-order $n_b=C_b+a m_b$, where $C_b=pE_b m_b$. The order $a$ follows from the derivative of $L_p$, as in the [exceptional rank proof](./hardy_pascal_carry_exceptional_fiber_rank_20261212.md).

Let $A_{b-1}$ be the module spanned by earlier digit products. Inductively it is an algebra with a basis of centered digit products, with orders $\sum_{i<b}k_i n_i$ for $0\le k_i<p$. These orders, divided by $p m_b$, represent every residue modulo $q/(p m_b)$ once: at each finer digit the order of the newest generator has leading base-$p$ digit $a\ne0$, and the earlier orders are multiples of the next coarser place. Consequently **every** series in $\mathbb F_p[[y^{p m_b}]]$ of order at least
$$
 H_b=(p-1)\sum_{i<b}n_i-q+p m_b
$$
belongs to $A_{b-1}$: for each term at such an order, choose the basis vector in its residue class and multiply by a nonnegative power of $T$. The maximum of the chosen basis orders is $(p-1)\sum_{i<b}n_i$; the last possible missing order in any residue lies at least $q$ below its chosen basis order. Cancel successively in increasing order and take the convergent sum over the complete coefficient ring.

For $b\ge1$, the recursion $C_{b+1}=pC_b+(p-1)m_b$ gives
$$
 (p-1)\sum_{i<b}n_i=C_b+(a-1)(q-pm_b).
$$
So $H_b\le C_b$, with equality at $a=2$. The constant part $R_b-G_b$ lives in $\mathbb F_p[[y^{p m_b}]]$ and has order at least $C_b$, hence lies in the previous algebra. Also $G_b^p$ lies in the same subring and has order $p n_b\ge C_b$. Thus adding digit powers of $R_b$ or of $G_b$ gives the same module, by binomial translation over the previous algebra, and the new module is still an algebra. At $b=0$ the constant difference is already in the coefficient ring and $G_0^p$ lies there by Frobenius. This starts the induction.

The final centered digit products have orders $M=\sum_{b<d}k_b n_b$ with different residues modulo $q$. Divide each product by $T^{\lfloor M/q\rfloor}$. In the row basis $1,y,\ldots,y^{q-1}$, their reductions modulo $T$ have distinct leading orders, so form a basis after sorting by those orders. The divided matrix is therefore unimodular. Summing the displayed $n_b$ with $k=\sum_b k_b p^b$ yields
$$
 \frac Mq=\frac{k+((p+1)a-p)\operatorname{rev}_d(k)/q}{p+1},
$$
as claimed. This proves the Smith form, not merely the determinant and the unthickened rank.

## Exact replay

The ordinary uncentered stage columns were built literally and the local matrix reduced by minimum-valuation pivoting. This checked all 1,192 invariant factors in 60 base fibers, over $p=3,5,7,11,13$ with $p^d\le81$. The input H below is a truncation precision strictly above the claimed maximum exponent.

```js
function colsAt(p,d,c,H){
 const q=p**d,N=q*H,mod=x=>(x%p+p)%p, inv=x=>{for(let a=1;a<p;a++)if(mod(x*a)===1)return a;throw Error('nonunit')};
 const one=[1], trim=a=>{while(a.length&&!a.at(-1))a.pop();return a};
 const mul=(a,b)=>{if(!a.length||!b.length)return [];let z=Array(Math.min(N,a.length+b.length-1)).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length&&i+j<N;j++)if(b[j])z[i+j]=mod(z[i+j]+a[i]*b[j]);return trim(z)};
 const plus=(a,b,coeff=1)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]??0)+coeff*(b[i]??0))));
 const pow=(a,k)=>{let z=one;while(k){if(k%2)z=mul(z,a);k=Math.floor(k/2);if(k)a=mul(a,a)}return z};
 let cols=[one];
 for(let b=0;b<d;b++){
  const m=p**(d-b-1),U=Array(m+1).fill(0);U[0]=c;U[m]=1;
  const V=pow(U,p), delta=plus(pow(V,p),V,-1);
  let R=[];
  if(p===2){R=b===0?U:mul([6,5,3,2].reduce((a,j)=>plus(a,pow(U,j)),[]),pow(delta,(4**b-4)/3))}
  else {for(let j=1;j<p;j++)R=plus(R,pow(U,j),mod((j%2?1:-1)*inv(j)));
   R=mul(R,pow(delta,(p**(2*b)-1)/(p+1)));}
  const next=[];for(let j=0;j<p;j++){const T=pow(R,j);for(const col of cols)next.push(mul(col,T))}cols=next;
 }
return cols;}
function smith(p,d,c,H){
 const q=p**d, mod=x=>(x%p+p)%p, inv=x=>{for(let a=1;a<p;a++)if(mod(a*x)===1)return a};
 const A=colsAt(p,d,c,H).map(v=>Array.from({length:q},(_,i)=>Array.from({length:H},(_,j)=>v[i+q*j]??0)));
 const val=v=>{let i=v.findIndex(x=>x!==0);return i<0?H:i};
 const out=[];
 for(let k=0;k<q;k++){
   let a=k,b=k,m=H;
   for(let i=k;i<q;i++)for(let j=k;j<q;j++){let h=val(A[i][j]);if(h<m){a=i;b=j;m=h}}
   if(m===H)throw Error('insufficient precision');
   [A[k],A[a]]=[A[a],A[k]];for(const row of A)[row[k],row[b]]=[row[b],row[k]];
   out.push(m);
   const P=A[k][k],z=inv(P[m]);
   for(let i=k+1;i<q;i++){
      const v=A[i][k],f=Array(H-m).fill(0);if(val(v)===H)continue;
      for(let t=0;t<H-m;t++){let x=v[m+t];for(let s=0;s<t;s++)x-=f[s]*P[m+t-s];f[t]=mod(x*z);}
      for(let j=k+1;j<q;j++){const B=A[k][j],C=A[i][j];if(val(B)===H)continue;for(let t=0;t<f.length;t++)if(f[t])for(let s=m;t+s<H;s++)if(B[s])C[t+s]=mod(C[t+s]-f[t]*B[s]);}
   }
 }
 return out;
}
```

This is a Smith theorem for the normalized linear register over a prime-field polynomial ring; it is not an integer prime-gap contraction.
