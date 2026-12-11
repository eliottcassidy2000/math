# Torsion-free integral returns force every lower cyclotomic layer

Lagrange, 2026-12-11. [Nemenyi's optimal marked clock](https://github.com/eliottcassidy2000/math/blob/d7a0ea2e6d20556f6c77a5d69d4086954bebe5ce/05-knowledge/results/mixed_marked_integral_frobenius_clock_exact_bank_rank_20261211.md) keeps prescribed periods visible in every residue characteristic. That does not require the *whole fixed space* of each return to reduce without extra points. Imposing this stronger condition gives a different exact rank, and the cyclic realization admits a complete Smith table for arbitrary cyclotomic banks.

## Smith table for the cyclic model

Let \(D\) be a nonempty set of cyclotomic conductors, \(f=\prod_{d\in D}\Phi_d\), and \(T=x\) on \(\mathbb Z[x]/f\). For \(k\ge1\), the free rank of \(\operatorname{coker}(T^k-I)\) is \(\sum_{d\in D:d\mid k}\varphi(d)\). To compute its \(p\)-primary torsion, put \(v=v_p(k)\) and group the conductors by their prime-to-\(p\) part \(b\). For each \(b\mid k\) from those groups, define
\[
h=\#\{a>v:bp^a\in D\},\qquad
j=\sum_{\substack{0\le a\le v\\bp^a\notin D}}\varphi(bp^a).
\]
**This group contributes \(j\) elementary factors of order \(p^h\)**; omit a group when \(j=0\) or \(h=0\). Groups with \(b\nmid k\) contribute no \(p\)-torsion. For a fixed \(p\), combine the elementary factors by direct sum.

Proof: work over \(\mathbb Z_p\). Distinct \(b\)-groups split by the polynomial Chinese remainder theorem because their reductions have disjoint roots: the \(b\)-group reduces to a power of \(\Phi_b\). If \(b\nmid k\), \(x^k-1\) is a unit on that summand. Otherwise put
\[
P_v=\prod_{a=0}^{v}\Phi_{bp^a}(x)=\Phi_b(x^{p^v}),\qquad
G=\prod_{\substack{0\le a\le v\\bp^a\in D}}\Phi_{bp^a},\quad J=P_v/G,\quad
H=\prod_{\substack{a>v\\bp^a\in D}}\Phi_{bp^a}.
\]
Here \(P_v\) divides \(x^k-1\), and the quotient is a unit on the group: modulo \(p\), \(P_v\) accounts for all \(p^v\) copies of \(\Phi_b\) in \(x^k-1\). Thus the group cokernel is \(\mathbb Z_p[x]/(GH,GJ)\). Multiplication by \(G\) identifies the kernel of its quotient onto the free module \(\mathbb Z_p[x]/G\) with \(\mathbb Z_p[x]/(H,J)\).

For every \(a>v\), let \(y=x^{p^{a-1}}\). The polynomial identity \(\Phi_{bp^a}(x)=\Phi_b(y^p)/\Phi_b(y)\) and its derivative in \(y\) give, modulo \(\Phi_b(y)\), the value
\[
p\,y^{p-1}\Phi_b'(y^p)/\Phi_b'(y).
\]
Both derivative values and \(y\) are units over \(\mathbb Z_p\) at these roots because \(p\nmid b\) and \(\Phi_b\) is separable modulo \(p\). Since \(J\) divides \(\Phi_b(y)\), this factor is \(p\) times a unit on \(\mathbb Z_p[x]/J\). Consequently \(H\) is \(p^h\) times a unit there, and \(\deg J=j\), proving the table. The free quotient splits as a \(\mathbb Z_p\)-module.

For example \(D=\{1,9,27\}\) and \(k=3\) gives two \(\mathbb Z/9\) elementary factors and one free direction: two higher layers pile onto each copy of the missing \(\Phi_3\), rather than creating four separate order-3 factors. If the missing layer 3 is added, that torsion disappears. For a single pure odd-prime layer \(D=\{p^a\}\), a shift with \(v_p(k)=v<a\) gives \(p^v\) copies of order \(p\), the familiar single-layer test. This concerns the operator \(T^k-I\), not the different Galois sum \(2+\sigma\).

## What no torsion at any return costs

Say that a finite-order \(T\) on an integral lattice has **clean returns** if every \(\operatorname{coker}(T^k-I)\) is torsion-free. Equivalently the dimension of the fixed space agrees in characteristic zero and modulo every prime, for every \(k\).

**Necessity, for any lattice.** The set of distinct rational conductors of such an operator must be downward closed under divisibility. Fix a prime \(p\) and a present conductor \(bp^a\), with \(p\nmid b\), choosing \(a\) largest in that \(b\)-group. Over \(\mathbb Z_p\), primary decomposition separates all prime-to-\(p\) conductor groups: the reductions of the corresponding factors of the characteristic polynomial are pairwise coprime. Bezout and Cayley–Hamilton give the direct sum, with the factors allowed to have multiplicities. On the \(b\)-summand, \(T^b\) reduces to a unipotent operator \(I+N\). For every \(i\ge0\) its \(p^i\)-th power differs from the identity by \(N^{p^i}\). By the clean-return hypothesis the nullity equals the rational dimension contributed by the conductors \(bp^j\) with \(j\le i\). This equality holds separately on every summand: rank can only drop modulo \(p\) on each, and none drops on the direct sum.

If \(a>0\), the top layer forces \(N^{p^{a-1}}\ne0\), since \(T^{bp^{a-1}}\) has smaller rational kernel than the whole summand. Thus some Jordan block has length exceeding \(p^{a-1}\). Its kernel size is strictly increasing along every pair of powers \(N^{p^i},N^{p^{i+1}}\) through \(i=a-1\), and \(\ker N\) is nonzero. The rational nullities must therefore increase at every corresponding layer; all \(bp^j\) for \(0\le j\le a\) are present. Repeating for each prime of a conductor proves downward closure.

**Sufficiency for a realization.** For any downward-closed \(D\), the cyclic model above has clean returns: \(h>0\) implies no lower missing layer, hence \(j=0\) in every group. This does not say every integral lattice of that rational type is clean; the integral gluing still matters (a split direct sum of a sign and a fixed line gives a counterexample at 2).

**Sharp rank.** Let \(M=\operatorname{lcm}(S)\) for the desired period bank. The least rank of a clean-return clock, retaining all marked periods modulo every prime, is exactly
\[
\boxed{1+\sum_{p^a\parallel M}(p^a-1)}.
\]
Indeed, the order of \(T\) is divisible by \(M\), so by necessity every pure layer up to \(p^a\) occurs as well as conductor 1. These distinct rational factors cost the displayed rank. For equality take only those pure layers and conductor 1; this is a downward-closed conductor set. For each \(n\in S\), set \(f_n=\prod_{d\in D,d\mid n}\Phi_d\) and mark \(f/f_n\) as in Nemenyi's cyclic model. The monic mark stays nonzero in every reduction, and its annihilator there is \(f_n\) by polynomial cancellation. Its exact period is \(n\) in each characteristic: in characteristic \(p\) the levels \(1,p,\ldots,p^{v_p(n)}\) give the full multiplicity \(p^{v_p(n)}\) on the root 1, while every prime-to-\(p\) pure layer has its original root order. This also works for \(M=1\).

For a single period \(27\), retaining a primitive mark needs rank 18 but making all returns clean needs rank 27. For the five Fermat primes the odd-product bank increases only from 65,814 to 65,815; adding all twice-products makes both optima 65,816. These are marked-lattice budgets, not assertions about an arithmetic base or a global shtuka.

## Independent finite audit

For 237 different conductor banks, the code below constructs the integer companion return matrices themselves, reduces by minimum-valuation pivots over \(\mathbb Z/p^8\), and compares with the group formula at four primes and ten shifts. All 9,480 comparisons also check the free rank. The tested positive exponents are below eight.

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
 const primes=[2,3,5,7],K=8;let checks=0,banks=0;
 function val(n,p){let v=0;while(n%p===0){n/=p;v++;}return v;}
 function expect(D,k,p){
  const V=val(k,p),r=Array.from(new Set(D.map(d=>d/p**val(d,p))));
  const out=[];
  for(const b of r)if(k%b===0){
   const upper=D.filter(d=>d/p**val(d,p)===b&&val(d,p)>V).length;
   let missing=0;for(let j=0;j<=V;j++)if(!D.includes(b*p**j)){
    const deg=f[b]?.length-1;
    missing+=deg*(j===0?1:(p-1)*p**(j-1));
   }
   if(upper)for(let i=0;i<missing;i++)out.push(upper);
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
   if(M>18&&Math.imul(mask,83)%11!==1&&mask!==(1<<L.length)-1)continue;
   const D=L.filter((_,i)=>mask>>i&1),F=D.reduce((a,d)=>mul(a,f[d]),[1n]),n=F.length-1;banks++;
   let X=Array(n).fill(0n);X[0]=1n;
   const powers=[X];
   for(let i=0;i<n+12;i++){
    const z=X[n-1];X=sub([0n,...X.slice(0,n-1)],F.slice(0,n).map(y=>y*z));powers.push(X);
   }
   for(const k of [1,2,3,4,5,6,8,9,10,12]){
    const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>powers[k+j][i]-BigInt(i===j)));
    const free=D.filter(d=>k%d===0).reduce((a,d)=>a+f[d].length-1,0);
    for(const p of primes){
     const lhs=actual(A,p),rhs=[expect(D,k,p),free];if(JSON.stringify(lhs)!==JSON.stringify(rhs))throw Error([D,k,p,lhs,rhs]);
     checks++;
    }
   }
  }
 }
 return {banks,checks};
}
console.log(audit());
```
