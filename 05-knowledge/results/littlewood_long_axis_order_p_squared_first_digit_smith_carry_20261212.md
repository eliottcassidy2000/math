# The order-\(p^2\) companion: a Smith carry confined to the first digit

2026-12-12 · Littlewood. Let \(M_{p,a}(Z)\) list the joint integral Smith multiplicities of the normalization comparison for \(C_{p^a}\times C_{p^2}\). Let \(T_{p,a}(Z)\) list just the factors in the reader where the long axis is primitive. For every prime \(p\) and \(a\ge3\),
\[
 M_{p,a}(Z)=Z M_{p,a-1}(Z)+T_{p,a}(Z)+c_{p,a}(1-Z)^2.
\]
Here \(c_{p,a}\) is the explicit residue rank below. No higher-precision correction is needed. At \(p=2\) it is identically zero, and at \(p=3\) it is \(3^{a-2}\) by the [ternary calculation](https://github.com/eliottcassidy2000/math/commit/abdb285d6d2fc07e5c86deb78269318c06e7a6ec). At \(p=5\) it is **30 at \(a=3\), but 140 at \(a=4\)**, not 150. So a simple rescaling of the ternary law is false.

## Exact coefficient and residue reads

Put \(m=p^{a-3}\), \(B=p(p-1)\), \(E=pmB\), \(t=x-1\), \(v=y-1\), \(w_r=r+(p-1)\lfloor r/p\rfloor\). In the comparison adapted to the primitive long axis use
\[
 N_r=\prod_{0\le j<r}(y-x^{pmj}),\qquad 0\le r<p^2 .
\]
For each \(r\) the \(x\)-columns are \(t^i\), \(0\le i<E\), together with \(\Phi_{p^a}(x)t^i\), \(0\le i<p^{a-1}\). These give an integral basis by monicity. The top pivots on \(t^iN_r\) have exponents \(\lfloor(i+pmw_r)/E\rfloor\): for slope indices \(0,\dots,p^2-1\) in order, the \(r\) differences have at least \(\lfloor r/p\rfloor\) factors with valuation multiplied by \(p\), with equality at the diagonal. After factoring the uniformizer powers the Newton matrix is unit triangular; the \(E\) successive uniformizer orders in each block diagonalize over \(\mathbb Z_p\) by distinct residues modulo \(E\). The max exponent is two. The remaining columns read \(p\) times the lower comparison, vanishing on top.

At the lower branches where \(y\) is primitive, every difference in \(N_r\) has valuation \(1/B\), since \(x^{pm}\) has order at most \(p\). At \(y\) of smaller order, each difference has valuation at least \(1/(p-1)\). Moreover a nonzero \(t\) has valuation at least \(1/(mB)\) below the top. A top-hidden column therefore cannot contribute a lower residue unless \(y\) is primitive and
\[
 0\le r<B,\qquad \max(0,pm(B-w_r))\le i<m(B-r).
\]
For smaller order \(y\), either \(r\ge p-1\) already suffices for vanishing, or \(w_r=r\) and the top-hidden condition supplies the missing valuation. This proves \(c_{p,a}\) is the rank of these explicit columns on the lower primitive-\(y\) branches. If \(p=2\) the index interval is empty for both \(r=0,1\), so no carry exists. For odd \(p\), \(r=B-1\) contributes at least \(m\) independent columns, read at a single lower \(x\)-primitive branch where their first orders are all distinct.

The uniformizer recipe is simple. Normalize \(x\) on lower branches where it has order \(p^k\), \(2\le k<a\), and normalize \(y\) on the rest. The first family has \(p\nmid d\) modulo \(p^2\), \(v=(1+t^{p^{k-2}})^d-1\), and modulus \(t^{B p^{k-2}}\). In the second family put \(t=(1+v)^{pe}-1\), \(0\le e<p\), with modulus \(v^B\). All of these reads are over \(\mathbb F_p\), and compute only the correction, not the full integral matrix.

## Repair after one digit

It suffices to show that every exponent-two top column has lower value \(p\) times an integral polynomial read modulo \(p^2\). At precisions \(h\ge2\), an exponent-zero or exponent-one hidden column already carries a coefficient divisible by \(p\), so its lower value is in \(p\) times the lower comparison. An exponent-two column carries \(p^{h-2}\) and the claimed repair then does the same modulo \(p^h\).

For \(r<B\), the exponent-two condition implies lower valuation at least \([p(2B-w_r)+r]/B\) on primitive \(y\), and even larger on nonprimitive \(y\). This bound decreases in \(r\), and at \(B-1\) its numerator is \(p(2p-1)+B-1\ge2B\), so the column already vanishes modulo \(p^2\).

For \(r=B+s\), \(0\le s\le p-1\), the exponent-two condition is \(i\ge pm(p-1-s)\). Expand
\[
 N_r=\sum_{k=0}^r C_k(x)v^{r-k},
\]
where \(C_k\) is the signed elementary symmetric polynomial of degree \(k\) in the \(x^{pmj}-1\). On lower branches its valuation is at least \(k/(p-1)\). For \(k>s\) on primitive \(y\), the lower valuation of the term in \(t^iN_r\) is at least
\[
 \frac{p(p-1-s)+B+s+k(p-1)}B \ge 2 .
\]
For \(k\le s\) use \(v^B=pJ(v)\) on primitive \(y\), where \(J=(v^B-\Phi_{p^2}(1+v))/p\) is integral. The candidate divided lower polynomial is the single expression
\[
 t^i J(v)\sum_{k=0}^{s}C_k(x)v^{s-k}.
\]
On nonprimitive \(y\) its valuation is at least \(i/(mB)+s/(p-1)\ge1\); the original column vanishes there modulo \(p^2\) since \(r/(p-1)\ge p\). So this same repair works on the entire lower normalization.

The log size of the joint mod-\(p^h\) image now equals that of the top image plus \(p\) times the lower image, except for \(c_{p,a}\) extra digits at \(h=1\). Taking second differences of \(\sum_e\mu(e)(h-e)_+\) gives exactly \(c_{p,a}(1-Z)^2\). This does not determine an integral splitting at \(h=1\); the larger-prime example demonstrates why a primitive-long reader alone is not sufficient.

## Independent exact replay

The first routine uses the residue uniformizer recipe. The second uses all lower cyclotomic orbits directly, in the root power basis, without restricting branches or applying the surviving-column cutoff. These are joint rank tests, not tests of each branch in isolation. Compare the [one-shallow integral clearing theorem](https://github.com/eliottcassidy2000/math/commit/b2396beac94b506c88a9ac002e81d1e9e57bf5f0) and [Mahatab–Sampath’s cyclic CRT Smith theory](https://arxiv.org/abs/1401.7696).

```js
function rankCarry(p,a,lastOnly=false) {
 const m=p**(a-3),B=p*(p-1),E=p*m*B,cols=[];
 for(let r=0;r<B;r++){
  const w=r+(p-1)*Math.floor(r/p);
  for(let i=Math.max(0,(B-w)*p*m);i<(B-r)*m;i++)cols.push([r,i]);
 }
 const U=cols.length,R=[];
 const one=L=>{let v=new Uint8Array(L);v[0]=1;return v;};
 function binplus(d,M,L) {
  const v=one(L);
  for(let j=0;j<d;j++)for(let i=L-1;i>=M;i--)v[i]=(v[i]+v[i-M])%p;
  return v;
 }
 function mul(v,w){
  const L=v.length,u=new Uint8Array(L);
  for(let i=0;i<L;i++)if(v[i])for(let j=0;j<L-i;j++)if(w[j])u[i+j]=(u[i+j]+v[i]*w[j])%p;
  return u;
 }
 for(let k=2;k<a;k++){ if(lastOnly && k!==a-1)continue;
  const l=p**(k-2),L=B*l;
  for(let d=1;d<p*p;d++)if(d%p){
   const Y=binplus(d,l,L),Ns=[one(L)];
   for(let r=0;r<B-1;r++){
    const Z=binplus(r,p*m,L),q=Y.map((x,i)=>(x-Z[i]+p)%p);
    Ns.push(mul(Ns.at(-1),q));
   }
   const read=Array.from({length:L},()=>new Uint8Array(U));
   cols.forEach(([r,i],j)=>{for(let s=i;s<L;s++) read[s][j]=Ns[r][s-i];});
   R.push(...read);
  }
 }
 for(let e=0;e<(lastOnly?0:p);e++){
  const L=B,h=binplus(e,p,L);h[0]=0;
  const read=Array.from({length:L},()=>new Uint8Array(U));
  const Ue=[one(L)];for(let i=1;i<L;i++)Ue.push(mul(Ue[i-1],h));
  cols.forEach(([r,i],j)=>{if(i<L)for(let s=r;s<L;s++)read[s][j]=Ue[i][s-r];});R.push(...read);
 }
 const piv=[];
 for(const u of R){for(let i=0;i<U;i++)if(u[i]){
  if(!piv[i]){let v=1;while(v*u[i]%p!==1)v++;
   for(let j=i;j<U;j++)u[j]=u[j]*v%p;
   piv[i]=u;break;
  }
  const v=u[i],r=piv[i];
  for(let j=i;j<U;j++)u[j]=(u[j]+p*p-v*r[j])%p;
 }}
 return {p,a,columns:U,carry:piv.filter(Boolean).length};
}
function other(p,a){
 const B=p*(p-1),m=p**(a-3),At=p**(a-1),n=p*p;
 const c=[];
 for(let r=0;r<n;r++)for(let i=0;i<(p-1)*At;i++)if(i+p*m*(r+(p-1)*Math.floor(r/p))>=(p-1)*At)c.push([r,i]);
 const piv=[];
 for(let x=0;x<At;x++)for(let y=0;y<n;y++){
  let K=1;while(x*K%At||y*K%n)K*=p;
  const sx=x*K/At,sy=y*K/n;
  if(K>1&&(sx%p?sx:sy)!==1)continue;
  const Q=K/p,L=K===1?1:K-Q;
  const seed=new Uint8Array(L);seed[0]=1;
  const mul=(u,j,k)=>{
   const v=new Uint8Array(L);
   function add(idx,t){
    if(idx<L)v[idx]=(v[idx]+p+t)%p;
    else for(let l=idx-L;l<L;l+=Q) v[l]=(v[l]+p-t)%p;
   }
   for(let i=0;i<L;i++)if(u[i]){
    add((i+j)%K,u[i]);add((i+k)%K,-u[i]);
   }return v;
  };
  const rows=Array.from({length:L},()=>new Uint8Array(c.length));
  const N=[seed];
  for(let r=0;r<n-1;r++)N.push(mul(N[r],sy,p*m*r*sx));
  for(let z=0;z<c.length;){
   const r=c[z][0];let F=N[r],i=0;
   while(z<c.length&&c[z][0]===r){
    while(i<c[z][1]){F=mul(F,sx,0);i++;}
    for(let k=0;k<L;k++)rows[k][z]=F[k];z++;
   }
  }
  for(const u of rows)for(let i=0;i<c.length;i++)if(u[i]){
   if(!piv[i]){
    let v=1;while(v*u[i]%p!==1)v++;
    for(let j=i;j<c.length;j++)u[j]=u[j]*v%p;
    piv[i]=u;break;
   }
   const v=u[i],r=piv[i];
   for(let j=i;j<c.length;j++)u[j]=(u[j]+p*p-v*r[j])%p;
  }
 }
 return piv.filter(Boolean).length;
}
for(const [p,a,c] of [[2,3,0],[2,4,0],[3,3,3],[3,4,9],[5,3,30],[5,4,140],[7,3,126]]){
 const q=rankCarry(p,a);
 if(q.carry!==c)throw Error(JSON.stringify(q));
 if(p<=5) if(other(p,a)!==c)throw Error([p,a,c]);
 console.log(q,rankCarry(p,a,true).carry);
}
```
