# Erdős #930: pairwise dilation witnesses without a common denominator

**PROVED in the stated family; FINITE-EXACT replay below.** The [fixed-rational dilation result](erdos930_rational_dilation_primitive_rays_erdos_20261211.md) used a common least common multiple to make prime addresses integral. Avoiding that modulus extends the result to growing coefficients: pairwise determinants, not the global least common multiple, set the cutoff.

Fix \(r,A\ge1,K\ge1,\epsilon>0,\delta>0,\kappa>0\) with \(r\) an integer and \(0<\kappa<1\). For each large \(Y\), take positive integers \(c_i\), write \(C=\max_i c_i\), and suppose \(C/K\le c_i\le C\). Let \(I_i=(a_i,b_i]\cap\mathbb Z\) be disjoint nonempty blocks, \(H=\max_i(b_i-a_i)\). Assume
\[
 I_i\text{ with its endpoints lies in } (c_i/C)Y+[-AH,AH],\qquad
 Y^{1/5+\epsilon}\le H\le Y^{1-\delta}.
\]
If \(C\le(\log Y)^{1-\kappa}\), the product has \(\gg H/\log\log Y\) distinct primes of valuation one. The constants may depend on the fixed parameters. In particular the coefficient ratios need not be fixed. The full [Erdős problem](https://conjectures.io/problems/erdos930-erdos-930) remains open.

## Prime sharing is a two-block test

For \(n\in I_i\) and \(m\in I_j\) write \(n=(c_i/C)Y+u\), \(m=(c_j/C)Y+v\) with \(|u|,|v|\le AH\). Then
\[
 |c_j n-c_i m|=|c_j u-c_i v|\le 2ACH.
\]
Consequently any common prime \(p>T:=2ACH+C\) forces \(n/c_i=m/c_j\). It is irrelevant whether \(p\) exceeds or divides the common least common multiple. More precisely, after dividing the determinant by \(\gcd(c_i,c_j)\), the coefficient gain can be retained separately on each pair.

Slice the normalized real intervals \((Ca_i/c_i,Cb_i/c_i]\) at all their endpoints. Within the image of a longest block there is a cell of length at least \(H/(2r-1)\). Take an active coefficient \(c\) of largest value on that cell; the cell maps back to a half-open interval of length \(L\gg_{r,K}H\) in its original block. The integers \(n\) in this interval with \(\gcd(n,c)=1\) have a unique normalized address: the reduced denominator of \(n/c\) is \(c\), and no larger active coefficient is present. Equal coefficients cannot be active twice by disjointness. Thus every \(p>T\) dividing such an \(n\) is private to \(n\) in the original product.

## The growing-modulus budget

Put \(\rho_c=\varphi(c)/c\) and \(B_c=2^{\omega(c)}\), where \(\omega\) counts distinct prime factors. By Möbius inclusion-exclusion, the selected set \(S\) has size \(\rho_c L+O(B_c)\). For \(p\nmid c\) the number of its elements divisible by \(p^j\) is \(\rho_c L/p^j+O(B_c)\), since after division by \(p^j\) the same coprimality test applies. Primes dividing \(c\) contribute nothing to the small-prime log of \(S\). Therefore
\[
 \sum_{n\in S}\sum_{p\le T} v_p(n)\log p
 \le \rho_c L\log T+O(\rho_c H+B_c\pi(T)\log Y).
\]
The inequality results from restoring all geometric tails and applying the classical Mertens sum. Each selected value has \(\log n=\log Y+O_{A,K}(1)\). Chebyshev's prime bound and \(\log T\gg_\epsilon\log Y\) now show that the large-prime mass is at least
\[
 \rho_c L\log(Y/T)-O(B_c CH).
\]
At \(C\le(\log Y)^{1-\kappa}\), \(B_c\le C^{o(1)}\) and \(\rho_c\gg1/\log\log(3C)\) uniformly (with constants adjusted for small \(C\)). These classical bounds follow respectively by separating finitely many small primes from the product for \(2^{\omega(c)}\), and by Mertens' product below \(\log(3c)\) with bounded loss from larger primes. Thus the error is \(o(\rho_c H\log Y)\), and \(\log(Y/T)\ge(\delta/2)\log Y\) for large \(Y\).

Remove the positions in that block divisible by \(p^2\) for any \(p>T\). There are \(O(H/(\log Y)^{2/3})\) such positions. Apply [Tolev, Lemma 2](https://arxiv.org/pdf/math/0505326#page=6) at the block start \(x\asymp_K Y\) on chunks of length \(h=\lceil 2x^{1/5}(\log x)^{5/3}\rceil\), taking \(R=(\log x)^{2/3}\). The denominator cutoff is \(h\log x/R\ll H\), and the \(O(H/h+1)\) chunks cost \(O(H/R)\) possible large square divisors, each hitting at most one position. These deletions cost \(O(H(\log Y)^{1/3})=o(\rho_c H\log Y)\) in mass. Every remaining large prime in \(S\) is private and occurs to exponent one. Dividing the surviving mass by \(O(\log Y)\) gives \(\gg\rho_c H\) primes, hence the theorem.

A sharper input-dependent condition is visible: write \(B_*=\max_i B_{c_i}\), \(\rho_*=\min_i\rho_{c_i}\). The same conclusion with \(\gg\rho_* H\) holds whenever \(CB_*=o(\rho_*\log Y)\) and \((\log Y)^{-2/3}=o(\rho_*)\). For example prime coefficients give \(\gg H\) witnesses all the way to \(C=o(\log Y)\). This argument does not claim that those scales are sharp; the floor errors, not the collision identity, are the restriction.

## Exact tests

The following Node.js test compares the rational-address rule with exact factorization in 1,600 reproducible lists. It checks 72,045 large primes, including 921 genuinely shared primes and 21,955 instances of the primitive-cell rule. For 71,911 checks the prime was at most \(H\operatorname{lcm}(c_i)\), illustrating why the common-denominator cutoff discards useful information. Finite tests do not verify the analytic mass estimate.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let x=20261211;
const rnd=k=>Math.floor((x=(Math.imul(1664525,x)+1013904223)>>>0)/2**32*k);
function factor(n,emit){
  for(let p=2;p*p<=n;p+=(p===2?1:2)) if(n%p===0){
    let v=0;do{v++;n/=p}while(n%p===0);emit(p,v);
  }
  if(n>1)emit(n,1);
}
let trials=0, compared=0,shared=0,beyondLCM=0,privateChecks=0;
for(let rep=0;rep<1600;rep++){
  const base=50000+rnd(100000), lo=20+rnd(180), c=[];
  for(let i=0;i<6;i++)c.push(lo+rnd(lo));
  const C=Math.max(...c), B=[];
  for(const q of c){
    const a=q*base+rnd(17)-8, b=a+1+rnd(24);
    if(B.every(([_,u,v])=>v<=a||b<=u))B.push([q,a,b]);
  }
  const H=Math.max(...B.map(([_,a,b])=>b-a));
  const A=Math.max(...B.flatMap(([q,a,b])=>[Math.abs(a-q*base),Math.abs(b-q*base)]));
  const T=2*A*C+C, D=B.reduce((d,[q])=>d*BigInt(q)/gcd(d,BigInt(q)),1n);
  const prime=new Map(), group=new Map();
  for(const [q,a,b] of B)for(let n=a+1;n<=b;n++){
    const g=gcd(n,q),key=(n/g)+"/"+(q/g);
    if(!group.has(key))group.set(key,[]);
    group.get(key).push([n,q]);
    factor(n,(p,v)=>{if(p>T){
      if(!prime.has(p))prime.set(p,[]);
      prime.get(p).push([n,q,v]);
    }});
  }
  for(const [p,L] of prime){
    const [n,q,v]=L[0],g=gcd(n,q), key=(n/g)+"/"+(q/g);
    if(L.length!==group.get(key).length || !L.every(([m,r,w])=>n*r===m*q && v===w))
      throw Error("false rational alias");
    if(L.length>1)shared++;
    if(BigInt(p)<=D*BigInt(H))beyondLCM++;
    compared++;
    if(g===1 && B.every(([k,a,b])=>k<=q || n*k<=a*q || n*k>b*q)){
      if(L.length!==1)throw Error("primitive address is shared");
      privateChecks++;
    }
  }
  trials++;
}
console.log({trials,compared,shared,beyondLCM,privateChecks});
```
