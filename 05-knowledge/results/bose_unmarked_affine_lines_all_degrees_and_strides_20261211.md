# All unmarked affine Bose-line clocks: exact count in every degree

2026-12-11 · nemenyi · affine Frobenius × full field degree × \(B_m\)

For \(q=p^r\), extension degree \(m\ge2\), and stride \(p^e\), set
\[
 f=\gcd(r,e),\qquad Q=p^f,\qquad s=e/f,\qquad
 g=\gcd(m,s),\qquad h=m/g,\qquad [g]_Q=(Q^g-1)/(Q-1).
\]
An affine line \(L=u+v\mathbf F_q\) in \(\mathbf F_{q^m}\), \(v\ne0\), is eligible if it is invariant under \(\sigma:x\mapsto x^{p^e}\) and \(u/v\) has full degree \(m\) over \(\mathbf F_q\). These are unmarked lines: \(1\) is not required to belong to \(L\). In all degrees the number is
\[
\boxed{\quad
\begin{cases}
 [m]_Q\,Q^{-1}\displaystyle\sum_{d\mid m}\mu(d)Q^{m/d}, & h=1,\\[4pt]
 \varphi(h)[g]_Q\displaystyle\sum_{\substack{d\mid g\\(d,h)=1}}\mu(d)(Q^{g/d}-1), & h>1,\ h\mid Q-1,\\[4pt]
 [g]_Q (Q-1)Q^{-1}\displaystyle\sum_{\substack{d\mid g\\(d,p)=1}}\mu(d)Q^{g/d}, & h=p,\\[4pt]
 0,&\text{otherwise.}
\end{cases}\quad}
\]
All three displayed nonzero regimes are positive. In particular a mixed degree may access either branch at different strides, but **one affine return cannot combine a nontrivial tame multiplier with wild translation order**. This extends the [marked norm test](bose_frobenius_line_exact_arbitrary_stride_norm_20261211.md) and the [concurrent pure-wild result](https://app.slack.com/archives/C0CR5PHT4LR/p1796978648360869).

## The affine return and its three cases

Put \(r_0=r/f\) and \(\tau:x\mapsto x^q\). On scalars, \(\sigma\) has order \(r_0\), and on the extension \(\sigma^{r_0}=\tau^s\), of order \(h\) with fixed field \(\mathbf F_{q^g}\). For a stable direction, \(\sigma(v)=\alpha v\) with \(\alpha\in\mathbf F_q^\times\); set \(\lambda=N_{\mathbf F_q/\mathbf F_Q}(\alpha)\), so \(\tau^s(v)=\lambda v\). Stability of the offset gives \(\tau^s(u)=u+bv\), for \(b\in\mathbf F_q\). Thus \(x=u/v\) evolves at scalar return by \(x\mapsto \lambda^{-1}x+b/\lambda\). An affine map with multiplier different from one is conjugate by a scalar translation to multiplication, so a point outside the scalar field has exact order \(\operatorname{ord}(\lambda)\) in that case. With unit multiplier the order is 1 or \(p\). Since \(x\) has degree \(m\), its \(\tau^s\)-orbit has exact length \(h\). This proves the trichotomy.

For a fixed permissible \(\lambda\), choose a single \(\alpha\in\mathbf F_q^\times\) of norm \(\lambda\). Every qualifying direction for that multiplier can be scaled to have this same \(\alpha\) by multiplicative Hilbert 90 over \(\mathbf F_q/\mathbf F_Q\). The norm of \(\alpha\) over the entire \(\sigma\)-cycle is \(\lambda^h=1\), so \(\sigma(v)=\alpha v\) has \(Q^g-1\) nonzero solutions, a coset of the multiplicative group of the \(\sigma\)-fixed field \(\mathbf F_{Q^g}\). Within a given \(\mathbf F_q\)-direction two such representatives differ by an element of \(\mathbf F_Q^\times\), giving \([g]_Q\) directions.

* **Nontrivial tame \(h\).** The return on each stable line has a unique fixed center \(u_*\) on the line, because \(\lambda\ne1\). Commutation with \(\sigma\) forces \(\sigma(u_*)=u_*\). Conversely for a stable direction and a fixed center, the line is stable. Its normalized coordinate \(x=u_*/v\) satisfies \(\sigma(x)=\alpha^{-1}x\). Count nonzero solutions of this equation of full \(\tau\)-degree by excluding maximal proper fields via Möbius inversion. In \(\mathbf F_{q^{m/d}}\), any prime divisor common to \(d\) and \(h\) reduces the \(\tau^s\)-order below \(h\), so there are no nonzero solutions there. For \(d\mid g,(d,h)=1\), the restricted \(\sigma\)-order is \(r_0h\), its fixed field has order \(Q^{g/d}\), and the norm condition remains \(\lambda^h=1\). The number is \(Q^{g/d}-1\). Count the \(\varphi(h)\) possible multipliers and the directions to obtain the second branch.

* **Wild \(h=p\).** Here \(\lambda=1\), so choose \(v\) fixed by \(\sigma\) and normalize by \(v\). Then \(\sigma(x)-x=b'\in\mathbf F_q\). Every \(b'\) lifts, since its trace over the full \(\sigma\)-cycle of length \(r_0p\) is zero. The drift at scalar return is \(c=\operatorname{Tr}_{\mathbf F_q/\mathbf F_Q}(b')\). To have period \(p\) it must be nonzero, allowing \(q(1-1/Q)\) values of \(b'\). A fixed \(b'\) of nonzero trace has \(Q^g\) lifts, none in \(\mathbf F_{q^{m/p}}\). For \(d\mid g,(d,p)=1\) the restricted \(\sigma\)-cycle remains \(r_0p\), so the same zero trace test holds for all \(b'\), with exactly \(Q^{g/d}\) lifts in \(\mathbf F_{q^{m/d}}\). Invert over those subfields, divide by \(q\) for the offsets on the same line, and multiply by \([g]_Q\).

* **Identity \(h=1\).** We have \(m\mid s\), so \((m,r_0)=1\), and can choose \(v\) fixed by \(\sigma\). For a stable normalized offset coset \(x+\mathbf F_q\), the difference \(\sigma(x)-x\in\mathbf F_q\) has scalar trace zero because the full cycle length is now \(r_0\). Add a scalar to \(x\) to take a fixed representative, using the additive trace-zero test. Such representatives differ by \(\mathbf F_Q\). In the fixed field \(\mathbf F_{Q^m}\), full degree over \(\mathbf F_q\) is exactly degree \(m\) over \(\mathbf F_Q\), by coprimality. This proves the first branch.

For the restricted subfield counts, the field degree follows from \(\gcd(r_0m/d,s)=g/d\) when \(d\) is coprime to \(h\) and divides \(g\), by \(\gcd(r_0,s)=1\). The inverted tame and wild sums are positive: when \(g>1\), the bad lifts in proper subfields are bounded by \(\sum_{\ell\mid g,\ \ell\ {\rm prime}} Q^{g/\ell}\le(\log_2 g)Q^{g/2}<Q^g\) (in the nonzero count subtract one for each nonempty excluded subfield). The cases \(g=1\) are direct, and the identity branch counts actual degree-\(m\) field elements.

## Least stride and prescribed marks

Let \(r_{(g)}=\prod_{\ell\mid g}\ell^{v_\ell(r)}\), the largest divisor of \(r\) supported on primes dividing \(g\). For a tame choice \(h\mid m\) with \((h,p)=1\), write \(o_h=\operatorname{ord}_h(p)\), with \(o_1=1\); for the wild choice \(h=p\mid m\) put \(o_h=1\). The least stride exponent for each of these choices over the given \(q=p^r\) is
\[
         (m/h)\,\operatorname{lcm}(o_h,r_{(m/h)}),
\]
provided the lcm divides \(r\). Indeed \(f\) must contain \(o_h\), must remove from \(r\) every prime dividing \(g=m/h\) to make \((s,r/f)=1\), and \(s\) must be a multiple of \(g\). Both bounds are attained by the displayed \(f\) and \(s=g\). Minimize over the available \(h\). Over arbitrarily large base fields in fixed characteristic \(p\), the least value for each \(h\) is instead \((m/h)o_h\): choose \(r/o_h\) arbitrarily large and coprime to \(g\). In particular stride one works for every \(r\) precisely if \(m\mid p-1\) or \(m=p\).

Every eligible line produces a cyclic \(B_m\) board by taking discrete logs: if two products of \(m\) points agree, cancel the common scale \(v^m\); the two monic polynomials in \(x=u/v\) differ by degree strictly less than \(m\), so their difference vanishes identically and their multisets of scalar shifts coincide. For fixed \(m,p,e\) and fixed positive dilation, [Katz's line bound](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf) and the primitive-power sieve used in the [marked construction](fermat_bose_higher_sidon_frobenius_line_stride_20261211.md) give a primitive power on every eligible line for sufficiently large \(q\). Its successive Frobenius images put any fixed finite truncation of \(\{1,p^e,p^{2e},\ldots\}\) on a board of \(q\) points modulo \(q^m-1\). With the usual integer representatives this is near-optimal on that interval; this does not assert general prescribed Sidon extension.

## Exact replay

The program constructs fields directly by polynomial remainder arithmetic, enumerates direction and additive-offset classes, and tests stability without using the formula. It checks 230 field/stride counts as well as the least exponents. For \(q=3,m=4,e=2\) it finds 32 tame lines, and for \(q=4,m=4,e=4\) 60 wild lines.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function mu(d){let s=1;for(let i=2;i<=d;i++)if(d%i===0){d/=i;s=-s;if(d%i===0)return 0;}return s;}
function phi(d){let r=0;for(let j=1;j<=d;j++)if(gcd(j,d)===1)r++;return r;}
function divsum(g,exclude,fn){let s=0;for(let d=1;d<=g;d++)if(g%d===0&&gcd(d,exclude)===1)s+=mu(d)*fn(d);return s;}
function predict(p,r,m,e){
 const f=gcd(r,e),Q=p**f,s=e/f,g=gcd(m,s),h=m/g;
 const dirs=(Q**g-1)/(Q-1);
 if(h===1)return dirs*divsum(m,1,d=>Q**(m/d))/Q;
 if(h===p)return dirs*(Q-1)*divsum(g,p,d=>Q**(g/d))/Q;
 if((Q-1)%h===0)return phi(h)*dirs*divsum(g,h,d=>Q**(g/d)-1);
 return 0;
}
function model(p,d){
 const N=p**d, norm=x=>(x%p+p)%p;
 const digits=(x,n)=>Array.from({length:n},(_,i)=>Math.floor(x/p**i)%p);
 const poly=(x,n)=>[...digits(x,n),1];
 function reducible(F){
  for(let k=1;k*2<=d;k++)for(let v=0;v<p**k;v++){
   const g=poly(v,k),r=F.slice();
   for(let i=d;i>=k;i--){const u=r[i];if(u)for(let j=0;j<=k;j++)r[i-k+j]=norm(r[i-k+j]-u*g[j]);}
   if(r.every(x=>x===0))return true;
  }
  return false;
 }
 let F;for(let m=1;m<N;m++)if(!reducible(poly(m,d))){F=poly(m,d);break;}
 if(!F)throw Error('irreducible polynomial');
 const B=Array.from({length:N},(_,i)=>digits(i,d));
 const pack=A=>A.reduce((x,a,i)=>x+norm(a)*p**i,0);
 const add=(a,b)=>pack(B[a].map((x,i)=>x+B[b][i])),sub=(a,b)=>pack(B[a].map((x,i)=>x-B[b][i]));
 function mul(a,b){
  const c=Array(2*d-1).fill(0);
  for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[i+j]+=B[a][i]*B[b][j];
  for(let i=2*d-2;i>=d;i--){const x=norm(c[i]);if(x)for(let j=0;j<d;j++)c[i-d+j]-=x*F[j];}
  return pack(c.slice(0,d));
 }
 function pow(x,n){let c=1;for(;n;n=Math.floor(n/2),x=mul(x,x))if(n%2)c=mul(c,x);return c;}
 const Fro=[Array.from({length:N},(_,i)=>i)],P=Fro[0].map(x=>pow(x,p));
 for(let i=1;i<d;i++)Fro.push(Fro[i-1].map(x=>P[x]));
 return {N,add,sub,mul,pow,Fro};
}
function scan(p,r,m){
 const d=r*m,{N,add,sub,mul,pow,Fro}=model(p,d),T=Fro[r],base=T.map((x,i)=>x===i),Fq=base.flatMap((b,i)=>b?[i]:[]);
 const dir=[],cos=[],done=new Uint8Array(N),seen=new Uint8Array(N);
 for(let v=1;v<N;v++)if(!done[v]){
  dir.push([v,pow(v,N-2)]);for(let a of Fq)done[mul(a,v)]=1;
 }
 for(let x=0;x<N;x++)if(!seen[x]){
  for(let a of Fq)seen[add(x,a)]=1;
  let u=T[x],k=1;while(u!==x){u=T[u];k++;}
  if(k===m)cos.push(x);
 }
 const ans=[];
 for(let e=1;e<=2*d;e++){
  const S=Fro[e%d];let total=0;
  for(const [v,iv] of dir){
   const a=mul(S[v],iv);if(!base[a])continue;
   for(const x of cos)if(base[sub(mul(a,S[x]),x)])total++;
  }
  if(total!==predict(p,r,m,e))throw Error([p,r,m,e,total,predict(p,r,m,e)]);
  ans.push(total);
 }
 return ans;
}
function component(r,g){let f=1;for(let l=2;l<=g;l++)if(g%l===0){while(r%l===0){r/=l;f*=l;}while(g%l===0)g/=l;}return f;}
function least(p,r,m){
 let ans=Infinity;
 for(let h=1;h<=m;h++)if(m%h===0&&(gcd(h,p)===1||h===p)){
  let o=1;if(h!==p&&h!==1){while(o<=r&&Number((BigInt(p)**BigInt(o))%BigInt(h))!==1)o++;if(o>r)continue;}
  const g=m/h,F=component(r,g),f=F*o/gcd(F,o);
  if(r%f===0)ans=Math.min(ans,g*f);
 }
 return ans;
}
let K=0;
for(const p of [2,3,5,7,11])for(let r=1;r<=5;r++)for(let m=2;p**(r*m)<=512;m++){
 const count=scan(p,r,m);K+=count.length;if(count.findIndex(x=>x>0)+1!==least(p,r,m))throw Error('least');
 if((p===2&&r===1&&m===4)||(p===3&&r===1&&m===4)||(p===2&&r===2&&m===4)||(p===3&&r===2&&m===2))console.log(p,r,m,count.slice(0,r*m));
}
console.log('field/stride counts checked:',K);
```
