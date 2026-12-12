# Exact rank on the exceptional Pascal carry fibers

[The normalized Pascal determinant](https://github.com/eliottcassidy2000/math/commit/60e9ee0241a4c2fead024e027d9281a5308b8a72) detects every exceptional base residue. Its multiplicity grows rapidly with dilation depth, but the **number of directions surviving** on a bad fiber stabilizes already at depth two.

For depth $d\ge2$ and $c\in\mathbb F_p$, the specialized rank at $Z=c$ is:
- $3$ at both binary residues;
- $p+1$ at $c=0,-1$ for odd $p$;
- $(p+3)/2$ at the other residues for odd $p$.

The rank anywhere off $\mathbb F_p$ is $p^d$ by the determinant result. At depth one the binary rank is $2$ everywhere; for odd $p$, the ranks at $0,-1$ and the other prime-field residues are $p$ and $(p+1)/2$, respectively.

## Proof

Put $q=p^d$. The fiber at $Z=c$ is $\mathbb F_p[y]/y^q$ via $x=c+y$, since $(c+y)^q=c+y^q$. At stage $b$, write $m=p^{d-b-1}$, $U=c+y^m$ and $V=U^p=c+y^{pm}$. The normalized columns, up to nonzero scalar factors, are products of the stage polynomials $R_b$ with exponents in $0,\ldots,p-1$. The leading norm factors from the determinant proof give, for odd $p$,
$$
 R_b=L_p(U)(V^p-V)^{(p^{2b}-1)/(p+1)},\qquad
 L_p(U)=\sum_{j=1}^{p-1}(-1)^{j-1}U^j/j .
$$
For $p=2$, $R_0=U$ and $R_b=Q(U)(V^2+V)^{(4^b-4)/3}$ for $b\ge1$, where $Q(U)=U^2(U+1)^2(U^2+U+1)$.

Every stage $b\ge2$ vanishes: its displayed exponent is at least $p^b$, and $V^p-V$ has $y$-order $pm=q/p^b$. For odd $p$ the exponent is $(p-1)(1+p^2+\cdots+p^{2b-2})\ge p^b$. For $p=2$ the inequality holds at $b=2$, and the exponent changes by $E\mapsto4E+4$ thereafter.

At odd $p$, $L_p'(U)=(1-U^{p-1})/(1+U)$ has simple zeros precisely at the prime-field residues other than $0,-1$. Hence the centered stage-zero polynomial has $y$-order $a q/p$, where $a=1$ at $0,-1$ and $a=2$ otherwise. Its powers have distinct orders until vanishing, giving rank $p$ or $(p+1)/2$. All of them lie in the subring $\mathbb F_p[y^{q/p}]$.

At stage one, $m=q/p^2$ and $(V^p-V)^{p-1}=y^{(p-1)q/p}$ in the fiber, since $V^p=c$. Thus $R_1$ squares to zero and multiplying it by any positive power of the centered stage-zero polynomial also gives zero. But $R_1$ adds one independent direction: $L_p(c+y^m)$ has a nonzero coefficient at $y^{am}$ with $1\le a\le2<p$, so the product has a nonzero term at an exponent strictly below $q$ that is not divisible by $q/p$. It cannot lie in the stage-zero subring. This does not require $L_p(c)$ itself to be nonzero.

For $p=2$, set $Y=y^{q/4}$. At either $c$, $Q(c+Y)=Y^2+Y^3$ modulo $Y^4$. The entire image therefore has basis $1,Y^2,Y^2+Y^3$, or equivalently $1,Y^2,Y^3$. Extra dilation stages add only zero columns. This also shows why the exceptional determinant multiplicity alone does not measure the number of surviving comparisons.

## Exact replay

The literal normalized stage polynomials were evaluated in the truncated polynomial ring and row-reduced in 115 fibers at primes $2,3,5,7,11,13$ with $p^d\le500$. The rank matched the formulas at every tested residue.

```js
function replay(p,d,c){
 const q=p**d,mod=x=>(x%p+p)%p, inv=x=>{for(let a=1;a<p;a++)if(mod(x*a)===1)return a;throw Error('nonunit')};
 const one=[1], trim=a=>{while(a.length&&!a.at(-1))a.pop();return a};
 const mul=(a,b)=>{if(!a.length||!b.length)return [];let z=Array(Math.min(q,a.length+b.length-1)).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length&&i+j<q;j++)if(b[j])z[i+j]=mod(z[i+j]+a[i]*b[j]);return trim(z)};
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
 const piv=[];let r=0;
 for(let v of cols){while(v.length){let j=v.length-1;if(!piv[j]){piv[j]=v.map(a=>mod(a*inv(v[j])));r++;break}v=plus(v,piv[j],-v[j]);}}
 return r;
}
```

This is a normalized linear comparison matrix, not a contraction theorem for integer prime gaps.
