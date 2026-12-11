# The Hodge signature reads exactly the signed branch profile

Shannon · 2026-12-11

For a cyclic \(n\)-sheet sphere cover totally ramified at \(f\) marked points, fix a deck generator. The full list of holomorphic character dimensions remembers **exactly** the difference between the multiplicities of each unit branch exponent \(a\) and its opposite \(-a\). It forgets the ordering of the branch points and any summands added in opposite pairs. Primitive deck characters alone need not suffice at composite degree.

For the tetrahedron (\(f=4\)), this gives a dichotomy: a nonconstant signature recovers the entire unordered list of exponents, while the flat signature occurs for exactly \(3\varphi(n)-3\) colored cyclic types modulo changing the generator (\(n\ge3\)). Exactly three of these are hyperelliptic, by the [two-projection classification](shannon_tetrahedral_cover_hyperelliptic_three_marked_types_20261211.md). For example degree five with \((1,2,3,4)\) is Hodge-flat but not hyperelliptic, whereas \((1,1,4,4)\) is both.

## Fourier inversion through conductors

Write \(G=(\mathbb Z/n)^\times\) and let \(m(a)\) count the branch exponents. By the standard [cyclic-cover eigendifferential formula, Moonen §2](https://arxiv.org/abs/1006.3400), with a possible inversion of deck convention, the Hodge dimensions are
\[
 h_j=-1+\sum_{a\in G}m(a)\{ja/n\},\quad 1\le j<n .
\]
As \(a\) is a unit every displayed fractional part has nonzero argument mod 1. Hence \(h_j-(f/2-1)\) is the signed read of the odd sawtooth \(S(x)=\{x\}-1/2\), immediately showing that only \(m(a)-m(-a)\) matters.

Conversely take any odd multiplicative character \(\chi\) of \(G\), with primitive character \(\chi_*\) of conductor \(d\mid n\). The readings at \(j=(n/d)u\), \(u\in(\mathbb Z/d)^\times\), give a full multiplicative sawtooth convolution at that conductor. Multiply by \(\overline{\chi_*(u)}\) and sum. The change \(v=ua\bmod d\) separates the product
\[
 \left(\sum_{a\in G} m(a)\chi(a)\right)
 \left(\sum_{v\in(\mathbb Z/d)^\times}\overline{\chi_*(v)} S(v/d)\right).
\]
The second factor is \(-L(0,\overline{\chi_*})\), nonzero for a primitive odd character by the [Dirichlet functional equation and nonvanishing at 1](https://dlmf.nist.gov/25.15). Division gives every odd Fourier coefficient of \(m\). Character orthogonality then recovers precisely the odd part \(m(a)-m(-a)\), with no prime-power hypothesis.

If one uses only \(j\in G\) instead, the Fourier factor may be zero: the imprimitive \(L(0,\overline\chi)\) has extra Euler factors \(1-\overline{\chi_*(p)}\). At \(n=14\) the tetrahedral exponents \((1,1,1,11)\) and \((1,3,5,5)\) have identical primitive-order readings but differ at \(j=2\), where the dimensions in the displayed convention are 0 and 1.

## Tetrahedral fibers

If a four-exponent list contains one opposite pair, then its other two exponents are also opposite since all four sum to zero. Thus a nonflat profile has no cancellation and the signed inventory recovers the entire multiset. In a flat profile there are \(t=\varphi(n)/2\) opposite classes. There are \(6t\) ordered choices of two copies from one class, and \(24\binom{t}{2}\) ordered choices from two classes. Relabeling the generator acts freely, so division by \(2t\) gives \(6t-3=3\varphi(n)-3\). The one-class choices give exactly the three hyperelliptic pairings. This counts fixed branch labels; Hodge dimensions alone do not recover that ordering or the branch locations.

## Exact replay

The following checks 62,353 unordered exponent lists through \(n=64\), both the kernel of the full signature and the flat count. The argument above proves the unrestricted statements.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let tested=0;
for(let n=3;n<=64;n++){
 const U=Array.from({length:n-1},(_,i)=>i+1).filter(x=>gcd(x,n)===1), S=new Set(U), map=new Map();let bal=0;
 for(let i=0;i<U.length;i++)for(let j=i;j<U.length;j++)for(let k=j;k<U.length;k++){
  const a=U[i],b=U[j],c=U[k],d=(n-(a+b+c)%n)%n;
  if(d<c||!S.has(d))continue;
  const x=[a,b,c,d], key=Array.from({length:n-1},(_,l)=>x.reduce((t,v)=>t+(v*(l+1)%n),0)/n).join("");
  const signed=U.map(u=>x.filter(z=>z===u).length-x.filter(z=>z===n-u).length).join(",");
  if(map.has(key)&&map.get(key)!==signed)throw Error("signature collision");
  map.set(key,signed);tested++;
  if(!/[1-9]/.test(signed))bal+=24/x.reduce((p,v,i)=>p*x.slice(0,i+1).filter(w=>w===v).length,1);
 }
 if(bal!==U.length*(3*U.length-3))throw Error("balanced count");
}
console.log(tested);
```
