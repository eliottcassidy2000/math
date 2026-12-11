# One integral clock for an arbitrary bank of marked periods
2026-12-11 · nemenyi · Frobenius toy models / Fermat clocks

[Hardy's glued dyadic clock](https://github.com/eliottcassidy2000/math/blob/eed957ff3c94dde33acc5c89646b84591598d1fc/05-knowledge/results/hardy_dyadic_marked_clock_minimum_glued_smith_20261211.md) preserves one period through reduction modulo 2. Here different periods can share one integral operator, one gluing, and at most one additional fixed direction.

Let \(S\ne\varnothing\) be any finite bank of positive integers. Seek a lattice \(L\), a finite-order \(T\in\operatorname{GL}(L)\), and a separate marked vector \(w_n\) for each \(n\in S\). Require \(w_n\) to have exact period \(n\) both integrally and in \(L/\ell L\) at every prime \(\ell\), and to be nonzero in each such reduction. (The latter matters for the period-one mark.) This implies the same exact periods modulo every integer \(\ge2\).

Write \(Q(S)=\{p^a:p^a\parallel n,\ n\in S\}\), so \(Q(S)\) keeps each required exact exponent only once. The optimal rank is
\[
\boxed{\quad \sum_{q\in Q(S),\ q\ne 2}\varphi(q)
 +{\bf1}_{\{1\in S\ \text{or some }n\in S\text{ is even}\}}
 +{\bf1}_{\{\text{some }n\in S\text{ is }2\bmod 4\}} .\quad}
\]
For example, \(\{4,8,9,12\}\) needs rank \(2+4+6+2+1=15\), not four independently realized clocks. The five known Fermat primes \(3,5,17,257,65537\) require rank 65,814 as individual periods; one may include every nonempty product of them at the same rank. Also including every twice-product raises the minimum by just two, to 65,816. This is a finite marked-lattice budget, not a global shtuka construction or a result about unknown Fermat primes.

## Reduction and the common cyclic model

Let \(D\) be the set of distinct cyclotomic conductors appearing in the rational representation. For a mark of period \(n\), its annihilator polynomial is some product of \(\Phi_d\) with \(d\mid n\), all from \(D\), so it is also killed by \(f_n=\prod_{d\in D,\ d\mid n}\Phi_d\). Distinct conductors each cost \(\varphi(d)\) in rank. Conversely set \(f=\prod_{d\in D}\Phi_d\), and use \(L=\mathbb Z[x]/(f)\), \(T=x\), \(w_n=f/f_n\). This is a lattice automorphism of finite order because \(f\mid x^{\operatorname{lcm}D}-1\). For nonempty \(f_n\) of positive degree the representative \(f/f_n\) is monic of degree \(<\deg f\), hence primitive. The annihilator over \(\mathbb Q\) and every residue field is precisely the corresponding \(f_n\), since one can cancel \(f/f_n\) in the polynomial ring before quotienting. Thus every ideal-theoretically possible period test is attained simultaneously, without choosing independent lattices prime by prime.

For \(\ell\nmid b\), reduction of \(\Phi_{b\ell^j}\) modulo \(\ell\) is \(\Phi_b^{\varphi(\ell^j)}\), including \(j=0\). For \(j\ge1\) this follows from the quotient \(\Phi_b(x^{\ell^j})/\Phi_b(x^{\ell^{j-1}})\), by taking powers in characteristic \(\ell\). The reductions of different prime-to-\(\ell\) conductors are disjoint and squarefree because their roots have distinct orders. Thus if \(n\) is the rational period, the \(\ell\)-prime-to part automatically survives. If \(a=v_\ell(n)>0\), the \(\ell\)-part survives exactly when some prime-to-\(\ell\) conductor group in \(f_n\) has multiplicity greater than \(\ell^{a-1}\), by \(x^{\ell^j u}-1=(x^u-1)^{\ell^j}\) modulo \(\ell\).

For odd \(\ell\), rational exactness already supplies a conductor of \(\ell\)-valuation \(a\) and hence at least \(\varphi(\ell^a)>\ell^{a-1}\) multiplicity. For \(\ell=2\), the combined multiplicity of *all* levels below \(a\) at one fixed odd conductor is \(2^{a-1}\); the top level supplies exactly the same amount. Hence the exact condition is a matched pair \(2^a b,2^j b\mid n\) in \(D\), with \(b\) odd and \(0\le j<a\). Having a top and bottom with distinct odd parts is not enough.

## Optimal rank

For the upper bound take all pure prime-power conductors in \(Q(S)\) (including 2 if required), and adjoin conductor 1 precisely when the first indicator is on. For each even mark, the top dyadic conductor shares its odd part \(1\) with the fixed direction; the preceding cyclic model glues them in characteristic two. The relevant pure odd factors already cover every odd-prime test. Period one uses the conductor 1.

For the lower bound, charge each required power \(q\ne 2\) to one conductor whose exact prime part is \(q\) and which divides a mark requesting it. Such a witness exists by rational exactness. On one conductor, these charged weights sum to at most its degree, because for a list of integers at least 2 the product is at least the sum (for a single entry they agree). Ignore any part 2 of weight one in that comparison. This pays the sum in the formula. If all marks are odd, conductor 1 costs one more when requested and has no charged prime-power weight.

If there is an even mark, take one with the **smallest positive dyadic exponent** \(a\). Its full mod-2 period requires the pair \(d=2^a b\) and \(e=2^j b\) above. Since \(a\) is smallest, \(e\) pays none of the required dyadic charges, and the pair has exactly the same possible odd charges, each counted only once. For \(b>1\), their sum is at most \(\varphi(b)\).
* If \(a=1\), no dyadic weight is charged to either member, and the two degrees sum to \(2\varphi(b)\). The surplus is at least 2 for \(b>1\), and is exactly 2 for \(b=1\).
* If \(a\ge2\), write \(U=\varphi(2^a)\), \(V=\varphi(2^j)\). For \(b>1\) the surplus is at least \((U+V)\varphi(b)-U-\varphi(b)\ge1\); for \(b=1\) it is at least \(V\ge1\).

This argument charges a full bank rather than merely taking the maximum of single-period ranks. It also explains why a rational direct sum with the correct rank need not work on an arbitrary integral lattice: the pair must share a primary block after reduction, not merely exist as unrelated rational summands.

## Replay

The following code builds cyclotomic polynomials by exact division, enumerates conductor sets for each small common modulus, tests exact periods using polynomial division over the residue fields, and optimizes over all nonempty banks. It checks the formula on 6,265 banks.


```js

const div=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
function powParts(n){
 const u=[];
 for(let p=2;p<=n;p++)if(n%p===0){
   let q=1;while(n%p===0){n/=p;q*=p;}u.push([p,q,q-q/p]);
 }
 return u;
}
const phi=n=>powParts(n).reduce((a,[, ,w])=>a*w,1);
const mon=n=>Array.from({length:n+1},(_,i)=>i===0?-1:i===n?1:0);
function xdiv(a,b,p=0) {
 const c=[...a],q=Array(Math.max(0,a.length-b.length+1)).fill(0);
 for(let i=a.length-b.length;i>=0;i--){
   const t=c[i+b.length-1];q[i]=t;
   for(let j=0;j<b.length;j++){
     c[i+j]-=t*b[j];if(p)c[i+j]=(c[i+j]%p+p)%p;
   }
 }
 return [q,c.every(v=>p?v%p===0:v===0)];
}
const cyclo=[null];
for(let n=1;n<=60;n++){
 let a=mon(n);
 for(const d of div(n))if(d<n){
   const [q,ok]=xdiv(a,cyclo[d]);if(!ok)throw Error("exact division");a=q;
 }
 cyclo.push(a);
}
const mul=(a,b)=>{
 const c=Array(a.length+b.length-1).fill(0);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];
 return c;
};
const out=[];
for(const N of [12,18,24,30,36,48,60]){
 const D=div(N),M=1<<D.length;
 const poly=[[1]],cost=[0],masks=D.map(n=>D.reduce((h,d,i)=>h|(n%d===0?1<<i:0),0));
 const best=Array(M).fill(Infinity);
 for(let s=1;s<M;s++){
   const bit=s&-s,i=31-Math.clz32(bit),a=s^bit;
   poly[s]=mul(poly[a],cyclo[D[i]]); cost[s]=cost[a]+phi(D[i]);
 }
 const survive=D.map((n,i)=>{
   const sub=new Set();
   for(let s=masks[i];s;s=(s-1)&masks[i]){
     // A mark of exact period n cannot have period n/p for any p|n.
     if(powParts(n).some(([p])=>xdiv(mon(n/p),poly[s])[1]))continue;
     if([...powParts(n).map(([p])=>p),7,11].some(p=>powParts(n).some(([l])=>xdiv(mon(n/l),poly[s],p)[1])))continue;
     sub.add(s);
   }
   return sub;
 });
 for(let s=1;s<M;s++){
   const m=survive.reduce((h,S,i)=>h|(S.has(s&masks[i])?1<<i:0),0);
   best[m]=Math.min(best[m],cost[s]);
 }
 for(let i=0;i<D.length;i++)for(let s=0;s<M;s++)if(!(s>>i&1))best[s]=Math.min(best[s],best[s|(1<<i)]);
 for(let s=1;s<M;s++){
   const V=D.filter((_,i)=>s>>i&1), Q=new Set(V.flatMap(n=>powParts(n).map(([,q])=>q)).filter(q=>q!==2));
   const target=[...Q].reduce((a,q)=>a+phi(q),0)+Number(V.some(n=>n===1||n%2===0))+Number(V.some(n=>n%4===2));
   if(best[s]!==target)throw Error(JSON.stringify({V,target,got:best[s]}));
 }
 out.push([N,M-1]);
}
console.log(out);

```
