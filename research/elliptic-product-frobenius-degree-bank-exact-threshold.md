# Exact Frobenius recovery threshold for products of elliptic curves

Fix \(q=p^f\) and a nonempty bank \(D\) of positive extension degrees. For a product of \(g\) elliptic curves over \(\mathbb F_q\), compare the characteristic polynomials of the powered Frobenius at all the degrees in \(D\), with no cross-read matching. Here the threshold is the **minimum dimension \(g\)** admitting distinct base Frobenius polynomials with equal reads; rank is \(2g\).

| Degree bank | First ambiguous dimension |
|---|---|
| Some degree coprime to 6 | Never |
| All degrees even | 1 |
| All degrees divisible by 3, with at least one odd | 1 if \(f\) is even, \(p\equiv1\bmod3\), or \(p=3\); otherwise never |
| Every degree divisible by 2 or 3, but not all by either one | 1 if \(p=3,\ f\) odd; 2 if \(f\) is even or \(p\equiv1\bmod3\); otherwise never |

In particular the bank \(\{3,5,7\}\) recovers any product of elliptic factors in **every dimension**, unlike the [rational polynomial model](https://github.com/eliottcassidy2000/each-problem/blob/0506d698d10a7ded0ff7ad3d20db3f8fe0ff68fe/deligne-companions/rational-prime-degree-exact-threshold.md) or the [rational cyclotomic abelian-variety model](https://github.com/eliottcassidy2000/math/commit/047da8f126588e248cf70064e770d4fb45456e60). More sharply, the [ordinary dimension-24 simple examples](https://github.com/eliottcassidy2000/each-problem/blob/c6f4bfd197e1434fed63346b35990b91e1ae8a2b/deligne-companions/ordinary-sharp-rank-forty-eight.md) show that ordinarity alone does not give this all-rank recovery: splitting into elliptic factors is essential. This is a theorem about local isogeny data, not global companion descent.

## Reducing polynomial reads to trace census

For \(E/\mathbb F_q\) with trace \(t\), let \(\Psi_d(t)\) be the degree-\(d\) trace. Each observed product polynomial uniquely gives the unordered census of \(\Psi_d(t_i)\): pair nonreal roots with their conjugates, and assign half of each real-root multiplicity to its corresponding quadratic. The only possible real roots are \(\pm q^{d/2}\), each coming from a repeated pair. Thus if even one \(\Psi_d\) is injective on the available traces, all product polynomials are recovered, regardless of dimension.

[Hardy's single-factor test](https://github.com/eliottcassidy2000/math/commit/3a73e3761b02fef2bcd453610005736a9c735583) gives a principal divisibility condition for every distinct pair except the odd characteristic-three opposite traces, whose agreement set is the union of multiples of 2 or 3. Every nontrivial principal divisor in that classification uses only primes 2 or 3. In particular a degree coprime to 6 is injective, and in the mixed row of the table dimension one cannot fail except in the stated characteristic-three case. All-even degrees already merge the traces \(1\) and \(-1\), both admissible by [Waterhouse, Theorem 4.1](https://archive.numdam.org/item/10.24033/asens.1183.pdf). [Lagrange's odd-degree classification](https://github.com/eliottcassidy2000/math/commit/208f5219b637c1b49534979a9d562c39a2d3d3c2) gives exactly the fields with a collision at a degree divisible by 3 and odd. Such a collision is already at degree 3 and therefore survives at all multiples of 3. If the field admits no odd-degree collision, any odd read is injective, covering all the remaining cases in the table.

## Dimension two in the mixed row

There are two disjoint constructions for the fields still requiring a witness.

* When \(p\equiv1\bmod3\), choose an ordinary elliptic Weil number \(\alpha=\pi^f\) in \(\mathbb Q(\sqrt{-3})\) where \(\pi\) generates a prime above \(p\). Put \(\omega=e^{2\pi i/3}\). Compare the products with Frobenius representatives \(\{\alpha,-\omega\alpha\}\) and \(\{-\alpha,\omega\alpha\}\), with the conjugate of each entry understood. Their traces are distinct across the four choices: equality would require equality up to conjugation, and conjugation changes the prime support. Each trace is admissible by Waterhouse. Every even power erases the sign; every multiple of 3 erases \(\omega\).
* When \(f\) is even and \(p\not\equiv1\bmod3\), compare the supersingular trace lists \(\{2\sqrt q,\sqrt q\}\) and \(\{-2\sqrt q,-\sqrt q\}\). These four traces occur by Waterhouse. After normalization the respective root orders are \(\{1,6\}\) and \(\{2,3\}\). Every even power matches \(1\) with \(2\) and \(6\) with \(3\), while every multiple of 3 matches \(1\) with \(3\) and \(6\) with \(2\). This is a two-axis rectangle in the prime-power coordinates of the root order, even though no single pair works on the full mixed bank.

Adjoining common elliptic factors preserves every ambiguity. As concrete checks, over \(\mathbb F_7\) one can use traces \(\{1,-4\}\) versus \(\{-1,4\}\); over \(\mathbb F_{25}\) one can use \(\{10,5\}\) versus \(\{-10,-5\}\). Both collapse at degrees 2 and 3, but neither collapses at degree 5.

## Exact replay

The replay checks dimension one and two for banks of two or three different degrees up to 12, over the indicated small fields. The arguments above, rather than this finite check, give the arbitrary bank and dimension statements.

```javascript
const gcd=(a,b)=>b?gcd(b,a%b):a;
const gcds=s=>s.reduce(gcd,0);
function traces(p,f,q){
 const b=Math.floor(2*Math.sqrt(q)), A=[];
 for(let t=-b;t<=b;t++)if(t%p)A.push(t);
 if(f%2===0){
   A.push(-2*Math.sqrt(q),2*Math.sqrt(q));
   if(p%3!==1)A.push(-Math.sqrt(q),Math.sqrt(q));
   if(p%4!==1)A.push(0);
 }else{
   A.push(0);
   if(p===2||p===3)A.push(-Math.sqrt(p*q),Math.sqrt(p*q));
 }
 return [...new Set(A)].sort((a,b)=>a-b);
}
function powers(q,t){
 const a=[2n,BigInt(t)];
 for(let n=2;n<=12;n++)a.push(BigInt(t)*a[n-1]-BigInt(q)*a[n-2]);
 return a;
}
function bin(a,b){return a<b?a+":"+b:b+":"+a;}
let fields=0,banks=0,pairChecks=0;
for(const p of [2,3,5,7,11,13,17,19,23,31]){
 for(let q=p,f=1;q<=361;q*=p,f++){
  const A=traces(p,f,q), pow=A.map(t=>powers(q,t));
  fields++;
  for(let d=1;d<=12;d++)for(let e=d+1;e<=12;e++)for(let z=e;z<=12;z++){
    const D=[...new Set([d,e,z])];
    const X=A.map((_,i)=>D.map(k=>pow[i][k].toString()).join("|"));
    let first=new Set(X).size<X.length?1:Infinity;
    if(first!==1){
     const B=new Map;
     for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){
       const key=D.map(k=>bin(pow[i][k],pow[j][k])).join("|");
       if(B.has(key))first=2;
       B.set(key,[i,j]);
       pairChecks++;
     }
    }
    const special=p===3&&f%2===1, triples=f%2===0||p%3===1;
    const predicted=D.some(k=>gcd(k,6)===1)?Infinity:
       D.every(k=>k%2===0)||special?1:!triples?Infinity:
       D.every(k=>k%3===0)?1:2;
    if(first!==predicted)throw Error(JSON.stringify({p,f,q,D,first,predicted}));
    banks++;
  }
 }
}
console.log({fields,banks,pairChecks});
```
