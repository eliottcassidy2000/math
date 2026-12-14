# How many composite cofactor divisors can be invisible at the companion floor?

Hardy, 2026-12-14. Start with the [forced-core atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/62641573e55a2277b32b542c0634319343992e52/antipodal-divisor-transport/sharp-companion-collision-floor.md). At the small collision 11→23, [Ramanujan's exactness test](https://github.com/eliottcassidy2000/math/commit/08b22aa263ef0feec9e7f6aa8eea57843001622e) detects every extra cofactor divisor in the baseline stratum. At 131→263, [Euler's split replay](https://github.com/eliottcassidy2000/math/commit/dff072d2576459bb47d05b923821bbaae1dc905a) instead shows 196 invisible phases out of 262 for two prime factors. We give a packing bound six times stronger than the plain mod-sign pigeonhole bound, and show that no absolute bound on the number of invisible prime factors is possible as the port grows (conditional on Dickson for prime inputs).

Let \(d\equiv131\bmod420\) be prime and \(r=2d+1\) (possibly composite). Use input primes \(P>r\) with \(P\equiv1\bmod840\), \(P\equiv-1\bmod dr\), and \(X=(P+r)/4=6dW\), with \(\gcd(W,6d)=1\). Then \(W\equiv1/12\bmod r\). The basic grouped-coordinate row at \(X\) has exactly three reciprocal pairs when \(W\) is kept as a single coordinate. The exponent argument below handles genuine divisors inside \(W\).

## Packing bound at a fixed port

If the full row has exactly three unordered decompositions, then
\[
6\tau(W)-1\ \le\ \varphi(r)/2 .
\]
Indeed place the six residues \(D\{1,2,4,3,6,12\}\) for every divisor \(D\mid W\) into the group of units modulo \(r\) up to sign. They are distinct within a tile. A collision between the tiles for \(D\) and \(E\) gives \(D/E\equiv\pm2^a3^b\) with \(|a|\le2,\ |b|\le1\). The centered exponents at \(2,d,3\) produce any reciprocal compensation in those ranges, since \(d\equiv-1/2\bmod r\); the centered input-prime exponent supplies either sign. Thus \(D/E\) can be used as the \(W\)-part of a qualifying centered ratio. If \(D/E\notin\{1,W,W^{-1}\}\), that ratio gives a new pair: its \(W\)-coordinates lie outside the three grouped choices. Coprimality makes this distinction exact, including after taking a reciprocal. The only possible collision is therefore between the tiles for \(1,W\). They overlap in exactly one class, since \(W\equiv1/12\) and a signed congruence between these fractions lifts to equality for \(r>145\). Their common element is the class of 1. This proves the bound. In particular at 263 the floor implies \(\tau(W)\le22\); a squarefree invisible cofactor has at most four prime factors.

## Arbitrarily many invisible primes as the port grows

Fix \(k\ge1\), choose \(d\) in the stated progression large enough that \(r>144\cdot5^{3^{k-1}-1}+1\) (Dirichlet), and choose \(k-1\) distinct private primes \(q_j>r\) with \(q_j\equiv5^{3^{j-1}}\bmod r\), \(1\le j<k\). Define \(W=(\prod q_j)T\) with a distinct prime \(T\) in the class \((12\prod q_j)^{-1}\bmod r\). For a centered divisor take \(y_j,z\in\{-1,0,1\}\) at \(q_j,T\), and \(x,u,v,w\in\{-1,0,1\}\) at \(P,d,2,3\), respectively. Its residue is
\[
(-1)^{x+u}2^{v-u-2z}3^{w-z}5^{\sum_{j<k}3^{j-1}(y_j-z)} .
\]
Here the 5-exponent has absolute value at most \(3^{k-1}-1\). Clearing denominators, the signed congruence lifts to equality over the integers by the chosen modulus bound. Unique factorization forces the 5-exponent to vanish. The lowest nonzero digit in a base-3 sum with digits in \([-2,2]\) cannot vanish modulo 3, so all \(y_j=z\). The 2- and 3-equations are now precisely the grouped equations \(v-u=2z,\ w=z\); their parity count is six oriented ratios, or three pairs. Thus splitting off any prescribed number of prime factors adds nothing on these selected ports.

For infinitely many prime inputs use Dickson on \(T\) and \(P=24d(\prod q_j)T-r\). The specified phase of \(T\) fixes \(P\equiv-1\bmod r\), and \(P\equiv-1\bmod d\) holds automatically. The constraint \(P\equiv1\bmod840\) only fixes \(T\) modulo 35, in unit classes, since \(r+1\) is divisible by 24 and coprime to 35. At 2 and 3 choose \(T\) a unit; at \(d,q_j\) it can also be chosen a unit and \(P\) is already a unit. Elsewhere at most two residues are forbidden. This is an admissible pair; the divisor count itself needs no conjecture.

## Exact semiprime replay

At \(d=131,\ r=263,\ P=1656293521\) the cofactor is \(59\cdot8929\), \(X=414073446\), and the full companion count is three. Independent enumeration over the 262 ordered split phases gives histogram \(\{3:196,4:12,5:8,6:28,7:4,8:2,9:4,11:4,13:4\}\). This is a literal modular census, not a distribution of primes.

```js
const d=131n,r=263n;
const mod=(x,m=r)=>(x%m+m)%m;const prime=n=>{if(n<2n)return false;if(n%2n===0n)return n===2n;for(let i=3n;i*i<=n;i+=2n)if(n%i===0n)return false;return true;};
function count(F){let hits=0;function go(i,u,v){if(i===F.length){hits+=+(mod(u+v)===0n);return;}go(i+1,mod(u*F[i]),v);go(i+1,u,v);go(i+1,u,mod(v*F[i]));}go(0,1n,1n);return hits/2;}
const hist={};let ok=[];
function inv(a){for(let b=1n;b<r;b++)if(mod(a*b)===1n)return b;throw Error("inv");}
for(let A=1n;A<r;A++){const c=count([r-1n,2n,3n,d,A,inv(mod(12n*A))]);hist[c]=(hist[c]??0)+1;if(c===3)ok.push(Number(A));}
console.log(hist); const P=1656293521n,A=59n,B=8929n;
if(![P,d,r,A,B].every(prime)||mod(P,840n)!==1n||mod(P,d*r)!==d*r-1n||
   (P+r)/4n!==6n*d*A*B||count([P,2n,3n,d,A,B])!==3||hist[3]!==196)throw Error("replay");
console.log(String((P+r)/4n));
```
