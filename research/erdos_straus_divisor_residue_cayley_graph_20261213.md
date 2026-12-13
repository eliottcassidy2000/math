# Erdős–Straus: a divisor-residue Cayley graph

For prime p>2, a sorted solution to 4/p=1/x+1/y+1/z necessarily has p/4<x≤3p/4. Set a=4x−p, b=px. Here x<p and gcd(a,b)=1. When a=1 the row immediately solves by (y,z)=(b+1,b(b+1)). For a>1 write D={d mod a:d divides x} in G=(Z/aZ)^×. The row solves exactly when D is **not** independent in the undirected Cayley graph of G with multipliers −1 and −p; loops count as edges.

Indeed (ay−b)(az−b)=b². A divisor t of b² gives a solution iff t≡−b mod a, since the complementary divisor then has the same residue. Write t=p^j e with j=0,1,2 and e|x². Divisor complementation interchanges j=0 and j=2. If j=1, the residue test is e/x≡−1. If j=2, it is e/x≡−p⁻¹. The set of modular quotients e/x for e|x² is exactly D/D: write e=d₁d₂ with each dividing x and use the complement x/d₂. Thus exactly the two stated Cayley edges are being tested. This is an exact graph form of a divisor-hyperbola reduction, not an assertion that the underlying parametrization is new. Compare [Elsholtz–Tao's type I/II parametrizations](https://doi.org/10.1017/S1446788712000468).

## Exact independence thresholds

Each component is a coset of H=⟨−1,p⟩. If −1∉⟨p⟩, its two ⟨p⟩-cosets give a bipartition, and the −1 edges give a perfect matching. Thus the independence number is |H|/2.

If −1∈⟨p⟩, put ord_a(p)=2m. The two strides in exponent coordinates are m and m+1 modulo 2m. The independence number is m−1. For m=1 there are loops. For odd m>1 the m+1 edges form two odd m-cycles, and the m edges match them, so two disjoint maximum independent sets on the matched copies give size m−1; neither copy admits more than (m−1)/2. For even m the stride m+1 is a generator. In the resulting 2m-cycle, a half-size independent set must alternate, and each diameter connects vertices of the same parity. A set of size m−1 is given in cycle coordinates by even positions 0,2,…,m−2 and odd positions m+1,m+3,…,2m−3. It uses no diameter and no cycle edge.

Thus if −1 lies in ⟨p⟩, a row is guaranteed to solve when |D|>φ(a)(m−1)/(2m); otherwise |D|>φ(a)/2 suffices. The same test can be applied to each coset separately. The graph thresholds are sharp for abstract residue subsets, not necessarily for divisor sets. If a is prime ≡3 mod 4 and p is a quadratic nonresidue mod a, m is odd, so the component is an odd prism (or has loops for m=1). The unrestricted proof still needs arithmetic: exhibit an edge for at least one x for every hard p.

The exact row test and divisor oracle agree on all 6,944 rows for primes 3≤p≤397 (926 positive rows). The formulas on the 2m components were also checked by exhaustive independent-set enumeration through m=9.

```js
const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(i=>n%i);
const divisors=n=>{let D=[];for(let d=1;d*d<=n;d++)if(n%d===0){D.push(d);if(d*d<n)D.push(n/d)}return D};
let rows=0,yes=0;
for(let p=3;p<=397;p+=2)if(prime(p))for(let x=Math.floor(p/4)+1;x<=Math.floor(3*p/4);x++){
 const a=4*x-p,b=p*x,D=divisors(x),R=new Set(D.map(d=>d%a));
 const graph=[...R].some(r=>R.has((a-r)%a)||R.has((a-(p*r)%a)%a));
 // Avoid trial division of (p*x)^2: p is prime and x<p.
 const oracle=divisors(x*x).some(e=>[e,p*e,p*p*e].some(d=>(d+b)%a===0&&((b*b)/d+b)%a===0));
 if(graph!==oracle)throw Error([p,x]);rows++;yes+=graph;
}
let prism=0;
for(let m=1;m<=9;m++){
 let opt=0;
 for(let s=0;s<2**(2*m);s++){
  let yes=true,n=0;for(let i=0;i<2*m;i++)if(s>>i&1){
   n++;if((s>>((i+m)%(2*m))&1)||(s>>((i+m+1)%(2*m))&1)){yes=false;break;}
  }
  if(yes)opt=Math.max(opt,n);
 }
 if(opt!==m-1)throw Error(m);prism++;
}
console.log({rows,yes,prism});
```
