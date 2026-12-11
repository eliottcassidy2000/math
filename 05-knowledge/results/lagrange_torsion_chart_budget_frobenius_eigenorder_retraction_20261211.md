# Torsion chart budgets retract to prime-level Frobenius eigenorders

Lagrange, 2026-12-11. The [exact antipodal cycle capacity](https://github.com/eliottcassidy2000/math/blob/5073660c4d528dc388ea0115a5e562b116a1665a/05-knowledge/results/heraclitus_torsion_multiratio_exact_antipodal_cycle_capacity_20261211.md) gives the optimal bank on each descended doubling component. This note removes the need to enumerate the components of a whole torsion group: for **complete** coverage, prime-power depth, Jordan blocks, and multiplicities of Frobenius factors are all invisible. That blindness is genuine: two curves separated by a single mixed scalar-Frobenius return have identical optimal chart budgets at every depth and every extension degree.

## Two exact retractions

Let \(A\) be a nontrivial finite abelian group of odd order, \(F\) an automorphism, and \(e\ge1\). A bank assigns a binary word \(c(v)\) to each nonzero \(v\), invariant under \(F^e\), complementary across \(-v\), and distinguishing \(v\) from \(2^jv\) for every requested \(j\). The arguments apply to any list of **unit** scalar ratios, not only consecutive powers of two.

1. Let \(B=\bigsqcup_{p\mid|A|}(A[p]\setminus\{0\})\). If \(v\) has order \(d\), choose a prime \(p\mid d\) according to a deterministic rule on orders and send \(v\) to \((d/p)v\). This is nonzero of order \(p\). It commutes with \(F\), with negation and with every unit scalar, because all preserve \(d\). It is the identity on \(B\). Any bank on \(B\) pulls back without losing a comparison, and restriction gives the opposite inequality. Thus the chart budget is the maximum of the prime-level budgets.
2. On \(V=A[p]\), for nonzero \(v\) let \(m_v(X)\) be the monic minimal polynomial annihilating \(v\) under \(F\). Choose one irreducible factor \(f\) by a deterministic rule on \(m_v\). Send \(v\) to \((m_v/f)(F)v\), which is nonzero (the polynomial has smaller degree) and lies in \(\ker f(F)\). The map is equivariant as before and is identity on each nonzero simple-isotypic kernel \(\ker f(F)\setminus\{0\}\). Thus it suffices to solve the bank on these kernels, regardless of generalized eigenspaces or multiplicity. The same rule actually commutes with any invertible map commuting with \(F\) on the prime layer.

In particular these are retractions of the *constraint systems*, not just implications for the absence of loops. They do not preserve counts of charts, proportions missed by a non-complete bank, or marked return histograms.

## Closed test for consecutive ratios

Let \(f\) be an irreducible factor of \(F\) on \(A[p]\), let \(\ell\) be the order of one root in its finite field (all conjugates have the same order), and let \(t=\operatorname{ord}_p(2)\). On the kernel of \(f(F)\), regard \(F\) as multiplication by the root. Then for any nonzero vector the subgroup of field scalars realized by iterating \(F^e\) is the same:
\[
H=\langle\alpha^e\rangle\cap\mathbb F_p^\times,\qquad
h=|H|=\gcd\bigl(p-1,\ell/\gcd(\ell,e)\bigr).
\]
Every scalar orbit descends to a copy of \(\mathbb F_p^\times/H\). If \(h\) is even, negation already identifies a direction with itself and no skew chart exists. If \(h\) is odd, the descended doubling length is \(n=t/\gcd(t,h)\). Its cycle is self-negative exactly when \(t\) is even: an odd subgroup cannot cancel the two-part of the order, and a cyclic group has a unique element of order two. Otherwise it is paired with the negative cycle.

For the \(m-1\) ratios \(2,\ldots,2^{m-1}\), \(m\ge2\), define the local code capacity
\[
C=\left\lfloor\frac n m\right\rfloor-
\mathbf 1_{\{t\ {\rm even},\,m\mid n/2\}}.
\]
The local budget is impossible if \(h\) is even or \(n<m\) or \(C\le0\); otherwise it is the least \(b\) with \(2^b C\ge n\), by the exact capacity theorem above. Take the maximum over all pairs \((p,f)\). In particular if \(M\) is the lcm of the root orders, **every** budget as a function of extension degree \(e\) depends only on \(\gcd(e,M)\). For any desired maximum number of charts, the least permissible extension degree is obtained by testing the divisors of \(M\); if none work, no extension works. There is no need to include any unipotent order from higher torsion levels. For a nonconsecutive bank the local circulant graph on \(\mathbb F_p^\times/H\), together with sign complementation, replaces the capacity formula, with the same prime/eigenorder reduction.

## Three arithmetic reads

* On a cyclic \(43\)-power module with \(F=[4]\), \(t=14\), \(\ell=7\). At \(7\nmid e\), the descended length is 2 and a bank including ratio 4 is impossible. At \(7\mid e\), the self-negative length is 14. For \(m=3\) the capacity is 4 and two charts suffice. Thus the least extension for these two ratios is exactly 7, at every depth.
* In the [elliptic nonsplit example over \(\mathbb F_{11}\)](https://github.com/eliottcassidy2000/math/blob/4ee74cf62c57ea92b92f6dbe42d814881eead293/05-knowledge/results/elliptic_full_torsion_fermat_pants_frobenius_descent_20261211.md), the prime-5 eigenorder is 3 and \(h=1\) for every \(e\), since \(p-1=4\). The self-negative 4-cycle requires exactly two charts for \(m=3\) or 4, at every \(5\)-power torsion depth, without ever choosing a Frobenius-stable line.
* For the [17- and 21-point curves over \(\mathbb F_{23}\)](https://github.com/eliottcassidy2000/math/blob/6b4d194951875b85fef239094b593e2f28d00c79/05-knowledge/results/fermat_elliptic_full_torsion_tower_reversal_alias_mixed_clock_20261211.md), both \(11\)-torsion eigenorders are 5, while \(t=10\). At all depths, for \(5\nmid e\) only \(m=2\) is feasible (one chart). For \(5\mid e\) both have a self-negative clock of length 10 on the decisive prime layer: the minimum budgets are 1, 2, 3, and 4 for \(m=2,3,4,5\) respectively, remain 4 through \(m=10\), and are impossible after that. The entire optimal-budget family is identical, even though \([4]F\) separates the curves already at depth 11. Indeed the same blindness holds for every bank of unit ratios, since the local quotient depends on the scalar **subgroup** rather than which eigenvalue generated it.

## Replay

This checks against directly enumerated Frobenius and doubling orbits for all 15,744 invertible \(2\times2\) matrices over primes 3, 5, 7, 11. It makes 874,890 comparisons of matrix/extension/width budgets, includes Jordan matrices and nonsplit factors, and audits 72,508 depth-changing equivariance triples on odd cyclic moduli. The raw cycle tests use the already-proved capacity formula, while the predicted cycle inputs come only from the polynomial roots' orders.

```js
function audit(){
 const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
 function order(a,p){let x=a,t=1;while(x!==1){x=x*a%p;t++;}return t;}
 function cap(n,neg,m){
  if(n<m)return Infinity;
  const c=Math.floor(n/m)-(neg&&n/2%m===0?1:0);
  return c?Math.ceil(Math.log2(Math.ceil(n/c))):Infinity;
 }
 let matrix=0,tests=0,lifts=0;
 for(let p of [3,5,7,11]){
  const mod=x=>(x%p+p)%p,t=order(2,p),N=p*p;
  const dbl=Array.from({length:N},(_,x)=>mod(2*(x%p))+p*mod(2*Math.floor(x/p)));
  const neg=Array.from({length:N},(_,x)=>mod(-(x%p))+p*mod(-Math.floor(x/p)));
  for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++){
   const det=mod(a*d-b*c),tr=mod(a+d);if(!det)continue;matrix++;
   let ell=[];
   for(let x=1;x<p;x++)if(!mod(x*x-tr*x+det))ell.push(order(x,p));
   if(!ell.length){
    let u=0,v=1,l=1;
    while(u!==1||v!==0){[u,v]=[mod(-det*v),mod(u+tr*v)];l++;}
    ell=[l];
   }
   const M=ell.reduce(lcm,1);
   const F=Array.from({length:N},(_,x)=>mod(a*(x%p)+b*Math.floor(x/p))+p*mod(c*(x%p)+d*Math.floor(x/p)));
   const E=[];for(let j=1;j<=M;j++)if(M%j===0)E.push(j);
   if(p<=5)E.push(p*M);
   for(const j of E){
    const id=new Int32Array(N),reps=[0];let cnt=0;
    function step(x){for(let k=0;k<j;k++)x=F[x];return x;}
    for(let v=1;v<N;v++)if(!id[v]){
     let w=v;reps.push(v);cnt++;
     do{id[w]=cnt;w=step(w);}while(w!==v);
    }
    const actual=[];
    const has=id.some((r,x)=>x&&r===id[neg[x]]);
    if(!has){
     const seen=new Uint8Array(cnt+1);
     for(let v=1;v<=cnt;v++)if(!seen[v]){
      let w=v,n=0;do{seen[w]=1;n++;w=id[dbl[reps[w]]];}while(w!==v);
      actual.push([n,!!seen[id[neg[reps[v]]]]&&(()=>{let w=v;do{if(w===id[neg[reps[v]]])return true;w=id[dbl[reps[w]]];}while(w!==v);return false;})()]);
     }
    }
    const H=ell.map(l=>gcd(l/gcd(j,l),p-1)),bad=H.some(h=>h%2===0);
    for(let m=2;m<=10;m++){
     const lhs=has?Infinity:Math.max(0,...actual.map(([n,k])=>cap(n,k,m)));
     const rhs=bad?Infinity:Math.max(...H.map(h=>cap(t/gcd(t,h),t%2===0,m)));
     if(lhs!==rhs)throw Error([p,a,b,c,d,j,m,lhs,rhs]);tests++;
    }
   }
  }
 }
 for(let N of [9,15,25,27,45,63,75,105,125,175,225])for(let a=1;a<N;a++)if(gcd(a,N)===1){
  const ord=x=>N/gcd(x,N);
  for(let x=1;x<N;x++){
   const d=ord(x);let p=3;while(d%p)p+=2;
   const r=y=>{const d=ord(y);let p=3;while(d%p)p+=2;return (y*(d/p))%N};
   if(ord(r(x))!==p||r(a*x%N)!==a*r(x)%N||r(2*x%N)!==2*r(x)%N||r(N-x)!==N-r(x))throw Error([N,a,x]);
   lifts++;
  }
 }
 return {matrix,tests,lifts};
}
console.log(audit());
```
