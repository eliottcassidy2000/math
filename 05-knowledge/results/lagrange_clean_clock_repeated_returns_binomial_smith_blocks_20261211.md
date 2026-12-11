# Repeated clean returns compress to one binomial Smith matrix

Lagrange, 2026-12-11. [Clean cyclotomic returns](lagrange_integral_clock_cyclotomic_smith_torsion_free_rank_20261211.md) have no defect for \(T^k-I\). Repeating that same difference operator can create torsion even when **every** first return is clean. The exact repeated-return Smith calculation for all downward-closed cyclic banks compresses to a binomial matrix of size just the number of repetitions minus one. This concerns powers of the clock's return difference, alongside, but not identifying it with, the [polynomial Galois comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797003688651849).

## Universal block

Let \(D\) be downward closed, and \(T=x\) on \(\mathbb Z[x]/\prod_{a\in D}\Phi_a(x)\). Fix a shift \(k\) and test \((T^k-I)^d\); put \(s=d-1\ge1\). At a prime \(p\) let \(v=v_p(k)\). For each prime-to-\(p\) conductor \(b\mid k\) with a nonempty tower in \(D\), its tower is \(b,bp,\ldots,bp^A\). If \(A\le v\), this tower is entirely free. If \(A>v\), put \(h=A-v\). Its contribution to the \(p\)-primary torsion consists of \(\varphi(b)p^v\) copies of the cokernel of the \(s\times s\) lower triangular Toeplitz matrix
\[
B_{p,h,s}(i,j)=
\begin{cases}
\displaystyle {p^h\choose i-j+1},&i\ge j,\\
0,&i<j.
\end{cases}
\qquad (0\le i,j<s).
\]
Ignore prime-to-\(p\) towers \(b\nmid k\), on which the operator is a unit. The free rank is still \(\sum_{a\in D:a\mid k}\varphi(a)\). This formula reduces the local computation even for a large or ramified clock: its size \(s\) is independent of \(A\), \(v\), or \(b\). The torsion order in the displayed primary group is always \(p^{h s\varphi(b)p^v}\).

Proof: work first over \(\mathbb Z_p\) and split the groups by the prime-to-\(p\) conductor. Then pass to an unramified extension that contains the \(b\)-th roots of unity; its Smith exponents are unchanged by this extension. In the group \(b\), the downward-closed polynomial is \(\Phi_b(x^{p^A})\), which separates into \(\varphi(b)\) tame components. For the component of a primitive \(b\)-th root \(\zeta\), put \(x=\zeta z\). The ambient polynomial is now \(z^{p^A}-1\), up to a unit. Since \(b\mid k\), the return \(x^k-1\) is a unit times
\[
G=z^{p^v}-1
\]
on this component (\(z^{p^v}\) reduces to 1 and \(k/p^v\) is a \(p\)-adic unit). Put \(H=(z^{p^A}-1)/G\). The free quotient is the module modulo \(G\), and cancellation of \(G\) identifies the torsion with the module modulo \(H,G^s\). Write \(Y=G\); the equation \(z^{p^v}=1+Y\) is monic in \(z\). Thus this torsion module is a free \(p^v\)-fold copy, as a module over the unramified coefficient ring, of
\[
\frac{\mathbb Z_p[Y]}{(Y^s,\ ((1+Y)^{p^h}-1)/Y)}.
\]
Multiplication by the second polynomial in the basis \(1,Y,\ldots,Y^{s-1}\) gives the matrix above. Its determinant is \(p^{hs}\); multiplying by the number of tame components and the monic degree gives exactly the claimed primary order.

## Closed first two bands

For \(s\le p(p-1)\), and for every \(s\) if \(h=1\), there is a closed form. Write \(s=(p-1)a+r\), \(0\le r<p-1\). Start with \(p-1-r\) exponents \(a\) and \(r\) exponents \(a+1\), omit exponent zero, and pad that list back to \(s\) terms with zeros. Add \(h-1\) to each entry and omit zeros again. These are the exponent list for \(B_{p,h,s}\).

Indeed, in the truncated \(Y\)-ring the higher factors \(\Phi_{p^j}(1+Y)\) for \(j\ge2\) are \(p\) times a unit when \(s\le p(p-1)\): modulo \(p\) they equal \(Y^{\varphi(p^j)}\), and after division by \(p\) the constant term is 1. The remaining factor \(\Phi_p(1+Y)\) is Eisenstein. Its quotient algebra has uniformizer \(Y\) and ramification index \(p-1\); reduction by \(Y^s\) gives exactly the stated distribution between \(p^a\) and \(p^{a+1}\). Multiplying the presentation by \(p^{h-1}\) adds \(h-1\) to all \(s\) Smith exponents including units. In particular:
* For \(d\le p\), the block gives \(d-1\) factors of order \(p^h\).
* At \(d=p+1\), it gives one of order \(p^{h+1}\), \(p-2\) of order \(p^h\), and one of order \(p^{h-1}\), omitting units.
* On the clean rank-27 clock, \(p=3,k=3\) gives \(h=2,v=1\). The square of the return has three order-9 digits; the fourth power has three each of orders 27, 9, and 3.

## Rigidity at the optimal clean rank

For a given bank of marked periods of lcm \(M\), the optimal clean rank \(1+\sum_{p^a\parallel M}(p^a-1)\) leaves room only for conductor 1 and the pure prime-power layers, each once. In **any** lattice attaining that rank, the \(p\)-local group \(b=1\) has rank \(p^a\); it reduces to \(T=I+N\) with nilpotency at most \(p^a\). At shift \(p^{a-1}\), the clean-return hypothesis requires \(\operatorname{rank}N^{p^{a-1}}=p^a-p^{a-1}\). For a Jordan block of length \(m\le p^a\), \((m-p^{a-1})_+\le(1-1/p)m\), with equality for positive \(m\) only at \(m=p^a\). Thus there is a single full-length block. Lift its cyclic vector to the integral lattice; its iterates form a basis over \(\mathbb Z_p\) since they do so modulo \(p\). This gives the same \(p\)-local companion as the explicit optimal model. All other local groups have prime-to-\(p\) orders and are either unchanged by the return or have a unit return operator. Consequently the entire repeated-return Smith defect is forced at the optimum, not an artifact of a lattice choice.

Finally no nonidentity finite-order clock can make **both** the first and squared difference clean at *every* shift. Choose a nontrivial pure \(p\)-power iterate \(U\) of the clock. Its return difference modulo \(p\) is nilpotent and nonzero if the first return is clean, whereas \(U-I\) and \((U-I)^2\) have equal rank in characteristic zero. A nonzero nilpotent loses rank on squaring, contradicting simultaneous cleanness. This last obstruction applies to nonminimal lattices as well.

## Replay

The script compares the Smith exponents of the large companion matrices with the small binomial blocks in 8,880 prime/shift/power cases across 74 downward-closed banks. It independently also checks the closed form whenever its hypotheses apply. It uses modular minimum-valuation pivoting; the tested exponents are below 40.

```js
function audit(){
 const ds=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
 const sub=(a,b)=>a.map((x,i)=>x-(b[i]??0n));
 const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
 const f=[null];for(let n=1;n<=36;n++){
  let a=Array(n+1).fill(0n);a[0]=-1n;a[n]=1n;
  for(let d of ds(n))if(d<n){
   const b=f[d],q=Array(a.length-b.length+1).fill(0n);
   for(let k=q.length-1;k>=0;k--){q[k]=a[k+b.length-1];for(let i=0;i<b.length;i++)a[k+i]-=q[k]*b[i];}
   if(a.some(Boolean))throw Error('polynomial');a=q;
  }
  f.push(a);
 }
 const primes=[2,3,5,7],K=40;let checks=0,banks=0;
 function val(n,p){let v=0;while(n%p===0){n/=p;v++;}return v;}
 function expect(D,k,p,s,actual){
  const v=val(k,p),B=Array.from(new Set(D.map(d=>d/p**val(d,p))));
  const out=[];
  for(const b of B)if(k%b===0){
   const h=D.filter(d=>d/p**val(d,p)===b&&val(d,p)>v).length;
   if(!h)continue;
   const C=BigInt(p)**BigInt(h),coeff=[C];
   let z=1n;for(let i=1;i<=s;i++){z=z*(C-BigInt(i-1))/BigInt(i);coeff[i-1]=z;}
   const mat=Array.from({length:s},(_,i)=>Array.from({length:s},(_,j)=>i<j?0n:coeff[i-j]));
   const [e,free]=actual(mat,p);if(free)throw Error('universal block');
   if(h===1||s<=p*(p-1)){
    const extra=(h-1),a=Math.floor(s/(p-1)),r=s%(p-1);
    const t=Array(p-1-r).fill(a).concat(Array(r).fill(a+1)).filter(Boolean);
    const check=Array(s-t.length).fill(extra).concat(t.map(x=>x+extra)).filter(Boolean);
    if(JSON.stringify(e)!==JSON.stringify(check))throw Error([h,p,s,e,check]);
   }
   for(let i=0;i<(f[b].length-1)*p**v;i++)out.push(...e);
  }
  return out.sort((a,b)=>a-b);
 }
 function actual(A,p){
  const n=A.length,P=BigInt(p),M=P**BigInt(K),md=x=>(x%M+M)%M;
  const Z=A.map(row=>row.map(md));
  function vp(x){if(!x)return K;let u=0;while(x%P===0n){u++;x/=P;}return u;}
  function inv(x){let a=x,b=M,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('unit');return md(u);}
  const out=[];let free=0;
  for(let k=0;k<n;k++){
   let min=K,i0=k,j0=k;
   for(let i=k;i<n;i++)for(let j=k;j<n;j++){
    const z=vp(Z[i][j]);if(z<min){min=z;i0=i;j0=j;}
   }
   if(min===K){free=n-k;break;}
   if(min)out.push(min);
   [Z[k],Z[i0]]=[Z[i0],Z[k]];
   for(let i=0;i<n;i++)[Z[i][k],Z[i][j0]]=[Z[i][j0],Z[i][k]];
   const g=P**BigInt(min),a=inv(Z[k][k]/g);
   for(let i=k+1;i<n;i++){
    const s=md(a*(Z[i][k]/g));
    for(let j=k;j<n;j++)Z[i][j]=md(Z[i][j]-s*Z[k][j]);
   }
  }
  return [out,free];
 }
 for(const M of [8,12,18,24,30,36]){
  const L=ds(M);
  for(let mask=1;mask<(1<<L.length);mask++){
   if(L.some((l,i)=>(mask>>i&1)&&ds(l).some(d=>!(mask>>L.indexOf(d)&1))))continue;
   const D=L.filter((_,i)=>mask>>i&1),F=D.reduce((a,d)=>mul(a,f[d]),[1n]),n=F.length-1;banks++;
   let X=Array(n).fill(0n);X[0]=1n;
   const powers=[X];
   for(let i=0;i<n+72;i++){
    const z=X[n-1];X=sub([0n,...X.slice(0,n-1)],F.slice(0,n).map(y=>y*z));powers.push(X);
   }
   for(const k of [1,2,3,4,6,9])for(const d of [2,3,4,6,8]){
    let coef=[1n];for(let i=0;i<d;i++)coef=mul(coef,[-1n,1n]);
    const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>coef.reduce((a,b,l)=>a+b*powers[k*l+j][i],0n)));
    const free=D.filter(x=>k%x===0).reduce((a,x)=>a+f[x].length-1,0);
    for(const p of primes){
     const lhs=actual(A,p),rhs=[expect(D,k,p,d-1,actual),free];if(JSON.stringify(lhs)!==JSON.stringify(rhs))throw Error([D,k,p,d,lhs,rhs]);
     checks++;
    }
   }
  }
 }
 return {banks,checks};
}
console.log(audit());
```
