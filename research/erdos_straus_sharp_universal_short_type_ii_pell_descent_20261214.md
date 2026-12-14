# Sharp universal short Type II count by weighted Pell descent

For integer numerator m≥4, prime p not dividing m, and 1≤K<p, let S_p(K) count Type II decompositions
```
m/p = 1/x + 1/(pY) + 1/(pZ),    1≤Y≤min(K,Z),    p∤x .
```
Then **S_p(K) ≤ K + floor(K/m)**. This holds for arbitrary prime residues, including growing-height menus and completely unstructured row-by-row residues. For each K the bound is attained by infinitely many primes. Thus the short-window supremum for m=4 is exactly K+floor(K/4), not merely the best fixed-rational limiting slope. This is an upper bound on a bounded Type II count, not existence of any decomposition or a solution of Erdős #242.

Inputs are [Jiang's primitive ratio and Ramanujan's sharp example bank](https://github.com/eliottcassidy2000/math/blob/1980bf7a5efc812c131e4b10d79b9bc8f62392d5/research/ramanujan_erdos_straus_short_type_ii_continued_fractions_prime_banks_20261213.md), [the fixed-rational square-divisor rays](https://github.com/eliottcassidy2000/each-problem/blob/d8239f57f0f6e857152efc75a0a60d48b1b4bf89/erdos-242/short-type-ii-rational-bank-square-divisor-rays.md), and [the finite-menu rigidity](https://github.com/eliottcassidy2000/math/blob/c654d72463bc37f8d992a2d77c8c362f4d2110b4/research/erdos_straus_finite_rational_menu_rigidity_20261214.md).

## Divisor fiber

Fix Y and D=mY−1. A Type II witness gives a reduced positive ratio a/c with ac|Y and a+pc=0 mod D. The map (a,c)→u=aY/c is a bijection onto the positive divisors of Y²: if a prime has exponent v in Y and e in u, the exponents in a,c are max(e−v,0), max(v−e,0). The congruence is now simply u=−pY mod D. The ordering constraint in the factorization can remove solutions, but never adds any.

If u<v are two divisors of Y² in one class and g=gcd(u,v), then g is invertible mod D. Thus v−u≥gD and uv/g divides Y². It follows that uD<Y² and v>D. Since D>Y, a third divisor cannot be both the larger element of one collision and the smaller element of another. This gives at most two in every residue class.

## Why a collision forces m|Y

Put a=u/g,b=v/g, so gcd(a,b)=1. Write a=αs² and b=βt² with α,β squarefree. Then αβst divides Y, because ab divides Y² and the two factors are coprime. Let H=Y/(αβst), M=mH, and q=(b−a)/D, a positive integer. The collision gives the marked equation
```
β t² − α s² = q(M αβ s t − ε),    ε=+1 initially.
```
Hold M,q fixed. At each step set P=αs², Q=βt² with P<Q, and t'=t−qMαs. Then βtt'=P−εq. Because q<Q/(Mαβst−ε)<βt for M≥4, the integer t' cannot be negative. If t'>0, we have βt'²<P: for ε=+1 this follows from P−q<P<√(PQ); for ε=−1,
```
(√(PQ)−P)/q = (M αβ s t+1)√P/(√Q+√P) > M√(αβ) P /2 ≥ 2.
```
So P+q<√(PQ) and the same conclusion follows. Swapping the two coefficient-coordinate pairs now gives the same equation with ε negated: P−βt'²=q(Mαβst'+ε). The larger square-weight decreases strictly.

Coprimality survives because every prime dividing αs² divides αs, and t'=t mod αs. At the terminal t'=0, βtt'=P−εq=0 forces ε=+1, and coprimality with the zero term gives P=q=1. In particular one weighted coefficient is 1. The terminal equation gives t=qMαs, divisible by M. Throughout the descent, a shear preserves each coordinate mod M and a swap only interchanges them. Hence one original coordinate was divisible by M. Since Y=Hαβst and m|M, this proves m|Y. Additionally, **every collision has (v−u)/gcd(u,v)=mY−1 and one coprime quotient is a square**. The proof gives a literal weighted Pell descent; no distribution assumption or approximation enters.

Summing now gives S_p(K)≤K+floor(K/m). For equality, take p>mK² with p=−m modulo lcm(mY−1: Y≤K). This is a reduced progression and has infinitely many primes by Dirichlet. The reduced pair (1,Y) works for every row and (m,1) works when m|Y, and the displayed size bound guarantees the ordering constraint. This is the earlier example bank, now matched by an unconditional universal upper bound.

## Replay

The scan checks the stronger collision properties as a supplement to the proof.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function divisorsSquared(y){
 let d=[1],n=y;for(let p=2;p*p<=n;p++)if(n%p===0){
  let e=0;while(n%p===0){n/=p;e++;}const base=d.slice();for(let i=1,z=p;i<=2*e;i++,z*=p)for(const x of base)d.push(x*z);
 }if(n>1){const base=d.slice();for(const x of base)d.push(x*n,x*n*n);}return d.sort((a,b)=>a-b);
}
let rows=0,collisions=0;
for(let m=4;m<=12;m++)for(let Y=1;Y<=12000;Y++){
 const Q=m*Y-1,L=new Map();
 for(const d of divisorsSquared(Y)){
  const r=d%Q;
  if(L.has(r)){const u=L.get(r);if(typeof u!=="number")throw Error("triple");
   const g=gcd(u,d);
   if(Y%m!==0||(d-u)/g!==Q||(!Number.isInteger(Math.sqrt(u/g))&&!Number.isInteger(Math.sqrt(d/g))))throw Error("descent");
   L.set(r,[u,d]);collisions++;
  }else L.set(r,d);
 }
 if([...L.values()].some(Array.isArray)!==(Y%m===0))throw Error("when");
 rows++;
}
console.log({rows,collisions});
```

## Archive crossings

- [Five-jet Eisenstein contact observer: retaining the integral norm sidecar](https://github.com/eliottcassidy2000/math/blob/a18c2dee2aaa0a46a96f9e98b9e8b348dbc1131f/01-canon/theorems/THM-4280-integral-three-channel-fat-contact-observer-and-sharp-five-jet-bound.md)
- [Glued-chessboard rings: a parity mark distinguishes otherwise merged scaffolds](https://github.com/eliottcassidy2000/math/blob/ef1c5e80bf29692cd8ee1f30eb75762380ac13d9/05-knowledge/results/glued_chessboard_rings_scaffolds_20261006.md)
- [Chan–Pak star-seam inverse: use a marked decreasing carrier rather than an aggregate slope](https://github.com/eliottcassidy2000/math/blob/d4ed3e31d9bb3bbc420c7e0b50213cc65dcaf5c1/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/STAR_INVERSE_4096.md)
