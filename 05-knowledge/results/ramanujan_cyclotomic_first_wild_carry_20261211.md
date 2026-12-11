# The first wild carry changes the norm image without changing the Smith budget

2026-12-11 · Ramanujan · **Proved in the fully split primitive cyclotomic evaluation model.**

Retain the notation of [the tame marked comparison](ramanujan_tame_equivariant_wild_cyclotomic_smith_20261211.md), with \(p\) odd and \(a\ge2\), \(H\) tame of order \(d\), and \(U\) wild of order \(h=p^{a-1}\). Let \(g=1+p\) generate \(U\), \(x=g-1\), \(Q=O/(\pi^{p+1})\), and \(m=(p-1)/d\). Over \(Q\), \(x^h=0\). At the **first depth beyond the fixed-image range**, the exact \(\eta^k\)-part of the evaluation cokernel is
\[
 \bigoplus_{j=0}^{m-1} Q[x]/(x^h,R_{k+dj}),\qquad
 R_\ell=
 \begin{cases}
 \pi x^{h-1}+\pi^p x^{h-2}, & \ell=1,\\
 \pi^\ell x^{h-1}, & \ell\ne1 .
 \end{cases}
\]
Thus just one marked sector changes: the character \(\eta\) if \(d>1\), or the unmarked sector if \(d=1\). The full underlying \(Q\)-Smith factors are the same as one would obtain by extending the shallow fixed-image formula one more step. But that extension is **wrong as a representation**: the wild norm \(x^{h-1}\) has image of length two, not one, in the exceptional summand. Across all summands the total norm-image length increases by exactly one.

## Proof

The normalized cyclotomic valuation gives, for any unit \(u\) and \(0\le s<h\),
\[
 \zeta^{u g^s}-\zeta^u\equiv us\,\pi^p\pmod{\pi^{p+1}},\qquad \pi=\zeta-1 .
\]
Indeed \(g^s\equiv 1+sp\bmod p^2\), and any residual multiple of \(p^2\) changes the root only at order at least \(p^2\) (or not at all). Also \(\zeta^p-1\equiv\pi^p\bmod \pi^{p+1}\) by the binomial theorem since \(v_\pi(p)=\varphi(p^a)>p\). The unit-linear polynomial \(W\) of the tame comparison has \(W(Y)\equiv Y\bmod(\pi Y,Y^2)\), so the same congruence applies to \(W(\zeta^{u g^s})-W(\zeta^u)\). All powers \(W^\ell\) with \(\ell\ne1\) are therefore fixed modulo \(\pi^{p+1}\) (for \(\ell\ge2\), the difference gains another factor \(\pi\)). The single linear power \(W\) retains the orbit ramp \(s\).

In the tame sector \(\eta^k\), the ordered Newton columns with \(j\ge m\) vanish at this depth: their first possible exponent is \(k+2(p-1)\ge p+1\). The remaining columns span exactly the evaluation of \(W^{k+dj}\), \(0\le j<m\), by the triangular change of basis for those first columns. Choose one coarse representative \(r_i\) per tame orbit of nonzero residues mod \(p\); there are \(m\) such \(U\)-orbits after restricting to tame eigenvectors. The normalized basepoint columns
\[
 b_{ij}=\frac{W(\zeta^{r_i})^{k+dj}}{\pi^{k+dj}}
\]
are an invertible matrix over \(Q\): their reductions are \(r_i^k(r_i^d)^j\), with pairwise distinct \(r_i^d\) in the residue field. Changing the \(m\) copies of \(Q[U]\) by the inverse of this matrix preserves the marked action.

Identify the point supported at \(g^s r_i\) with \(g^{-s}\) in its \(Q[U]\) block. Then the constant orbit vector is \(N=\sum_{s=0}^{h-1}g^{-s}=x^{h-1}\). The ramp \(J=\sum_{s=0}^{h-1}s\,g^{-s}\) satisfies \(xJ=N\) because \(h=0\) in \(Q\). Hence \(J=x^{h-2}+N\): the difference is a scalar multiple of \(N\), and its identity coefficient must cancel the \(-1\) of \(x^{h-2}\). The coefficient vector of the linear drift \(r_i s\pi^p\) reduces to the very same normalized column \(b_{i,j}\) with \(k+dj=1\). Thus after the invertible coordinate change, and since \(\pi^{p+1}=0\), only that summand has a ramp, and its relation generator is
\[
 \pi N+\pi^p J=(1+\pi^{p-1})\pi N+\pi^p x^{h-2}.
\]
Removing the unit gives \(R_1\). The resulting \(Q\)-span is already a \(Q[U]\)-submodule: \(xR_1=\pi^p N=\pi^{p-1}R_1\) at this truncation, and the other relations are annihilated by \(x\).

Finally the relation vector \(R_1\) has minimum \(\pi\)-valuation one so the ordinary \(Q\)-Smith comparison cannot distinguish it from \(\pi N\). But an \(O/(\pi^{p+1})\)-multiple \(bR_1\) lies in the norm line exactly when \(b\pi^p=0\), i.e. when \(b\) is divisible by \(\pi\). Its intersection with \(QN\) is \(\pi^2 QN\), giving the claimed norm read \(QN/\pi^2 QN\). This is a finite-depth comparison with a marked substitution, not a number-field frame height or an identification with arithmetic Frobenius.

## Exact replay

The following evaluates the linear drift and the fixed powers directly in the truncated cyclotomic ring. It verifies 48 wild orbit pairs and 162 fixed-power comparisons.

```js
const check=(q,s)=>{if(!q)throw Error(s)};
const ipow=(a,k,m)=>{let r=1n;while(k){if(k&1n)r=r*a%m;a=a*a%m;k>>=1n}return r};
const bin=(n,k)=>{let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a};
let wildPairs=0, fixedPowers=0;
for(const [p,a,d] of [[3,1,2],[5,1,2],[5,1,4],[7,1,2],[7,1,3],[7,1,6],
                     [3,2,2],[3,3,2],[5,2,2],[5,2,4],[7,2,3],[7,2,6]]){
 const q=p**a, D=q-q/p, M=D/d, pp=BigInt(p), qn=BigInt(q), mod=pp**BigInt(a+6);
 const norm=c=>((c%mod)+mod)%mod;
 const rel=Array.from({length:D+1},(_,i)=>Array.from({length:p},
  (_,j)=>j*q/p>=i?bin(j*q/p,i):0n).reduce((s,e)=>s+e,0n));
 const c=v=>[BigInt(v),...Array(D-1).fill(0n)], one=c(1), z=[1n,1n,...Array(D-2).fill(0n)];
 const plus=(u,v)=>u.map((x,i)=>norm(x+v[i])), neg=u=>u.map(x=>norm(-x));
 const scale=(u,s)=>u.map(x=>norm(x*s));
 const mul=(u,v)=>{
  const w=Array(2*D-1).fill(0n);
  for(let i=0;i<D;i++)for(let j=0;j<D;j++)w[i+j]+=u[i]*v[j];
  for(let i=w.length-1;i>=D;i--){const r=norm(w[i]);if(r)for(let j=0;j<D;j++)w[i-D+j]-=r*rel[j];}
  return w.slice(0,D).map(norm);
 };
 const power=(x,k)=>{let r=one;for(;k;k>>=1,x=mul(x,x))if(k&1)r=mul(r,x);return r};
 const vp=x=>{if(!x)return Infinity;let v=0;while(x%pp===0n){x/=pp;v++;}return v};
 const val=x=>Math.min(...x.map((r,i)=>D*vp(r)+i));
 const h=Array.from({length:q-1},(_,i)=>i+1).find(i=>new Set(Array.from({length:d},(_,k)=>ipow(BigInt(i),BigInt(k),qn))).size===d&&ipow(BigInt(i),BigInt(d),qn)===1n);
 check(!!h,"subgroup");
 const eta=ipow(BigInt(h),pp**BigInt(a+6),mod), invd=ipow(BigInt(d),mod-mod/pp-1n,mod);
 check(ipow(eta,BigInt(d),mod)===1n,"Teichmuller root");
 function W(u){let r=c(0);for(let j=0;j<d;j++){
   const t=Number(ipow(BigInt(h),BigInt(j),qn))*u%q;
   r=plus(r,scale(plus(power(z,t),neg(one)),ipow(eta,BigInt((d-j)%d),mod)));
 }return scale(r,invd)}
 const reps=[];const seen=new Set();
 for(let i=1;i<p;i++)if(!seen.has(i)){reps.push(i);for(let j=0;j<d;j++)seen.add(Number(ipow(BigInt(h),BigInt(j),pp))*i%p);}
 const u=Array.from({length:q/p},(_,t)=>reps.map(r=>r+p*t)).flat(), w=u.map(W), t=w.map(x=>power(x,d));
 if(a<2)continue;
 const pi=plus(z,neg(one)), piP=power(pi,p), gh=p+1, hSize=p**(a-1);
 for(const r of reps)for(let s=0;s<hSize;s++){
    const u=Number(ipow(BigInt(gh),BigInt(s),qn))*r%q;
    const diff=plus(W(u),neg(W(r)));
    check(val(plus(diff,neg(scale(piP,BigInt(r*s)))))>=p+1,"first wild drift");
    wildPairs++;
    for(let l=0;l<=p-2;l++)if(l!==1){
       check(val(plus(power(W(u),l),neg(power(W(r),l))))>=p+1,"unchanged higher/constant power");
       fixedPowers++;
    }
 }
}
console.log({wildPairs,fixedPowers});
```
