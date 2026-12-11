# Logarithmic deserts for the common-center Pollock chart

There are arbitrarily large **prime** bank centers \(m\) for which at least \(\gg m^{1/3}\) choices of the bank defect \(D\in[m^{2/3}/2,m^{2/3}]\) have the following property. The target
\[
 N=5T(m)+mD/2,\qquad T(x)=(x^3-x)/6
\]
has **no** representation as two reflected pairs about a common center \(C\) and a singleton with \(|C-m|\le c\log m\), for an absolute \(c>0\). Both integer and half-integer centers are excluded, with no further bound on the pair radii or the singleton beyond nonnegative integer arguments. The targets retain the congruences \(m\equiv1704860323\bmod24K,\ D\equiv220\bmod192K\), \(K=49\cdot121\cdot19\cdot23\cdot47\). Hence they retain the [all-prime local solubility of the fixed-target cubic–norm chart](cauchy_pollock_fixed_target_genus_one_local_solvability_20261211.md) for a suitable prime quotient shift. In particular that local theorem cannot be turned into an integer selector by only searching bounded or sublogarithmically many nearby center offsets.

This is a restricted-chart obstruction, not a counterexample to Pollock, and does not claim that these \(N\) lack arbitrary five-term representations. The earlier [moved-center Fibonacci obstruction](cauchy_pollock_fibonacci_segre_lines_and_prime_center_escape_20261211.md) concerns a different bank, bounds every individual index to a square-root neighborhood, and constructs an exact representation outside that chart. Here there is no individual radius bound, and the obstruction comes from intentionally coordinated center divisibilities.

## Exact gate for a marked center

For possibly half-integral \(C,x,z\) with \(C\pm x,C\pm z\) integral, the four paired terms equal
\[
 4T(C)+C(x^2+z^2).
\]
Thus if \(p\ge5\) divides \(2C\), then any representation forces \(T(w)\equiv N\bmod p\) for the singleton \(w\). Denominators 2 and 6 are units mod \(p\). The polynomial \(T\) is never surjective on \(\mathbb F_p\), since its distinct inputs \(0,1,-1\) all give zero. For each prime used below choose one omitted residue \(v_p\). We force \(N\equiv v_p\bmod p\) while leaving \(m\) invertible mod \(p\), so the \(D\) coordinate can realize this residue.

## A whole interval of half-integer centers

Take a large integer \(A\); for \(C=m+k/2\) the centers to block have \(0<|k|\le2A\). Reserve the finite prime set \(E\) consisting of the primes dividing \(6K\) and the three primes \(31,43,59\) used for the central norm below. Put \(R=2A+1\). For each prime \(5\le p\le R,\ p\notin E\), prescribe \(2m\equiv1\bmod p\). It then blocks *all* shifts with \(p\mid k+1\), using the same omitted residue \(v_p\). The \(k=-1\) shift is covered by any of these primes for large \(A\). Among the others, uncovered \(k+1\) have absolute value supported only on \(E\), including \(\pm1\). There are \(O((1+\log R)^{|E|})\) such integers, by bounding exponents at each prime of \(E\). For each uncovered nonzero shift \(k\), take a different prime \(p>R\) outside \(E\) and prescribe \(2m\equiv-k\bmod p\). These are all nonzero prime classes for \(m\).

Let \(P\) be the product of all primes used in these prescriptions. The small-prime part has logarithm \(O(R)\) by the elementary Chebyshev bound, or by the central-binomial-coefficient proof of that bound. The supplemental primes can be chosen successively by Bertrand, so if their number is \(u\), the log of their product is \(O(u\log R+u^2)=o(A)\). Consequently \(\log P=O(A)\). Using one prime for all covered shifts in its residue class is the reason the cost is \(O(A)\) rather than \(O(A\log A)\).

All \(m\) constraints combine by CRT with the existing invertible progression modulo \(24K\). Let \(Q=192K P(31\cdot43\cdot59)^2\). To leave enough room for the subsequent \(D\) choice, take an auxiliary prime \(q\in(Q^3,2Q^3)\) and impose \(m\equiv -1\bmod q\). The resulting reduced class modulo \(24K Pq\) admits a prime \(m\ll(24K Pq)^L\), with an absolute exponent \(L\), by [Linnik's theorem](https://www.impan.pl/shop/en/publication/transaction/download/product/83078). Also \(m\ge q-1\ge Q^3-1\). Thus \(m\) tends to infinity and \(\log m=O(A)\), so blocking \(|k|\le2A\) gives the asserted \(c\log m\) radius.

## The single center which stays prime

At \(C=m\), the same divisibility forces \(m\mid T(w)\) because \(m\) is prime, \(m>3\), and \(N\equiv0\bmod m\). Thus \(w\equiv0,\pm1\bmod m\). For large \(m\), positivity and \(T(w)\le N<T(2m-1)\) leave only \(w\in\{0,1,m-1,m,m+1\}\). According to the value of \(w\), the radius norm is
\[
 x^2+z^2=
 \begin{cases}
 D/2+(m^2-1)/6,& w=0,1,\\
 D/2+(m-1)/2,& w=m-1,\\
 D/2,& w=m,\\
 D/2-(m+1)/2,& w=m+1.
 \end{cases}
\]
The final row is negative. Force valuation exactly one at 31, 43 and 59, respectively, on the first three rows, by prescribing their values modulo \(31^2,43^2,59^2\). Each prime is \(3\bmod4\), for which a divisible sum of two integer squares is automatically divisible by the square of that prime. At an integer center both radii are integers.

The three norm prescriptions on \(D\), the prescriptions \(N\equiv v_p\bmod p\) for \(p\mid P\), and \(D\equiv220\bmod192K\) combine in one class modulo \(Q\). The coefficient \(m/2\) is invertible at every prescribed small prime outside the bank, so no condition is lost. The defect interval has length \(m^{2/3}/2\) and contains \(\gg m^{2/3}/Q\gg m^{1/3}\) elements of the class. This completes the obstruction including the prime center.

## Archive inputs and the physical lift

- [HYP-3553 the congruence metagraph](https://github.com/eliottcassidy2000/math/commit/203d2cfde3930d6db543c761fa8c04b105eece44) suggested retaining the congruence label as a marked vertex coordinate. Here the projection is \(k\mapsto(k\bmod p)\); one label \(-1\) controls many distinct center shifts, but no such projection substitutes for the actual integer center.
- [S96 mod-six nontransfer](https://github.com/eliottcassidy2000/math/commit/c892daa8ab03fc3174bb8b5aa956279328fde1bf) suggested isolating the truly bad modulus support rather than extending a single congruence test to those primes. The exceptional shifts are smooth on a fixed finite prime set and are handled separately.
- [S224 multiplicative frame and prime rulers](https://github.com/eliottcassidy2000/math/commit/76c4b9d7039f2f0a9a0a5c06885d579d4efdd393) suggested pairing an additive local shift with a multiplicative factor test. Their statistic is unrelated; here \(k+1\)'s prime factors compress the marked CRT constraints.

As with the stationary-current tournament, a consistent collection of local lifts does not force a physical witness in a specified distance window. In this arithmetic instance every shift has a fixed obstruction, even though at any one prime the chart can escape by moving its center in another residue. The next pointwise question is how to select an integer center beyond these deserts, or genuinely independent pair centers, not how to tighten a single local factor.

## Replay

The finite replay verifies the CRT assignment and singleton gate for 4,140 noncentral shifts, and the exact prime-central singleton and norm rules in 279 tests. It does not attempt to locate the large Linnik primes.

```js
const T=n=>(n*n*n-n)/6n, K=49n*121n*19n*23n*47n,L=192n*K;
const ls=[31n,43n,59n], omit=new Set([2,3,7,11,19,23,47,...ls.map(Number)]);
const mod=(x,p)=>(x%p+p)%p;
function inv(x,p){let a=mod(x,p),b=p,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("inverse");return mod(u,p);}
function crt([r,m],s,p){return [r+m*mod((s-r)*inv(m,p),p),m*p];}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function baseShift(m){return [(m*m-1n)/6n,0n,(m-1n)/2n];}
function fixNorm(D,m) {
 const b=baseShift(m);
 for(let i=0;i<3;i++){const l=ls[i];D=crt(D,2n*(l-b[i]),l*l);}
 return D;
}
let blocks=0,zeroChecks=0;
for(let A=1;A<=45;A++){
 const R=2*A+1,active=new Map(),witness=new Map();
 const low=[];for(let p=5;p<=R;p++)if(!omit.has(p)&&prime(p))low.push(p);
 for(const p of low)active.set(p,1);
 let next=R;
 for(let k=-2*A;k<=2*A;k++)if(k){
  let p=low.find(p=>(k+1)%p===0);
  if(p===undefined){do{next++;}while(!prime(next)||omit.has(next));p=next;active.set(p,-k);}
  witness.set(k,p);
 }
 let M=[1704860323n,24n*K];
 for(const [p,r] of active)M=crt(M,BigInt(r)*inv(2n,BigInt(p)),BigInt(p));
 const m=M[0]+M[1]**3n;
 let D=[220n,L];
 for(const [p] of active){
  const P=BigInt(p),image=new Set();
  for(let j=0;j<p;j++)image.add(mod(T(BigInt(j)),P));
  let y=0n;while(image.has(y))y++;
  if(y>=P)throw Error("surjective");
  D=crt(D,2n*(y-5n*T(m))*inv(m,P),P);
 }
 const dd=D[0],N=5n*T(m)+m*dd/2n;
 for(const [k,p] of witness){const P=BigInt(p);
  if((2n*m+BigInt(k))%P!==0n)throw Error("center gate");
  for(let j=0;j<p;j++)if(mod(T(BigInt(j))-N,P)===0n)throw Error("singleton gate");
  blocks++;
 }
}
for(let j=5;j<=499;j++)if(prime(j)){
 const m=BigInt(j),b=baseShift(m),D=fixNorm([220n,L],m)[0];
 const admissible=[];
 for(let w=0n;w<=2n*m-2n;w++)if(T(w)%m===0n)admissible.push(w);
 if(admissible.join()!==[0n,1n,m-1n,m,m+1n].join())throw Error("prime center");
 const N=5n*T(m)+m*D/2n;
 for(let i=0;i<3;i++){
  const w=[1n,m,m-1n][i],l=ls[i],S=(N-T(w)-4n*T(m))/m;
  if(S!==b[i]+D/2n||mod(S,l*l)!==l)throw Error("norm gate");
  zeroChecks++;
 }
}
console.log(JSON.stringify({blocks,zeroChecks}));
```
