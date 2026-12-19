# The three cubic cosets are real, but the full tribonacci period is not

Euler's [cubic projective coset note](https://github.com/eliottcassidy2000/math/blob/66187eaaccd745a89fdac7a80245fd47af7810a9/research/euler-chan-pak-tribonacci-projective-cubic-cosets.md) gives a valid projective-plane counting identity. For the particular tribonacci multiplier its hypothesis of order M=p²+p+1 at p≡1 mod 3 is impossible. In fact, whenever the cubic is irreducible, its root has order dividing M/3 in this prime class.

Put theta³=theta²+theta+1 and b=theta²−theta. Exactly over the integers, b²=theta²−1 and b³=2theta. Also Norm(b)=Norm(theta)Norm(theta−1)=1·2=2. In the irreducible cubic field over F_p this gives b^M=2. For p≡1 mod 3, M/3=1+(p−1)+(p−1)²/3 is 1 modulo p−1. Therefore theta^(M/3)=b^M/2^(M/3)=1. The identity does not require estimating the frequency of primes with maximal *allowed* order.

## What remains at order M/3

When the order is exactly M/3, it is coprime to p−1: gcd(M,p−1)=3 and 9 does not divide M. Hence a true clock visits the index-three projective coset **once**, not thrice. Its zero count is n_i, not 3n_i (the latter is the count on a deliberately tripled block). The one-point pairwise-zero intersection in [Riemann's note](https://github.com/eliottcassidy2000/math/blob/d46a143655c063aa094159bd81a27c04729d52da/research/riemann-chan-pak-uniform-return-pairwise-zero-phases.md) belongs to exactly one coset and contributes a single phase to that clock. Smaller orders may split a coset further.

More generally, take any two independent linear reads on the cubic state space. The p+1 possible ratios (including infinity) form a pencil of lines through their shared-zero point Q. Fix a line D with coset census n_0,n_1,n_2, write Q's coset as q, and classify every line as a multiplicative translate gD with g in coset j. The number of slopes in class j is exactly n_(q−j): the lines through Q are in bijection with points g⁻¹Q in D, and their coset is q−j. For a clock in coset i each such slope takes exactly n_(i−j)−[i=q] phases. This removes the shared zero from the ratio count rather than silently treating it as infinity. The three counts n are not all equal, so the three cyclically shifted census vectors distinguish the three translate classes.

Checks: direct state iteration gives periods 331, 469, 1519 and 3169 at p=31,37,67,97 respectively. The upper bound was replayed for all 377 irreducible primes p≡1 mod 3 below 20,000 by polynomial exponentiation. The pencil formula was independently checked on every one of 8,697 centers in seven cubic projective planes (p=7,13,19,31,37,43,61) using the norm form a³+d b³+d² c³−3dabc for X³=d with d a noncube. These statements concern counts of local divisibility phases, not simultaneous prime realization or Chan–Pak coverage.

```js
const pencilReplay = function(){
const out=[];
const mod=(a,p)=>(a%p+p)%p;
const pow=(a,n,p)=>{let x=1;while(n){if(n%2)x=x*a%p;a=a*a%p;n=Math.floor(n/2)}return x};
for(const p of [7,13,19,31,37,43,61]){
const w=Array.from({length:p-2},(_,i)=>i+2).map(a=>pow(a,(p-1)/3,p)).find(t=>t!==1);
const d=Array.from({length:p-2},(_,i)=>i+2).find(a=>pow(a,(p-1)/3,p)===w);
const pts=[];for(let b=0;b<p;b++)for(let c=0;c<p;c++)pts.push([1,b,c]);for(let c=0;c<p;c++)pts.push([0,1,c]);pts.push([0,0,1]);
const color=pts.map(([a,b,c])=>{const n=mod(a**3+d*b**3+d*d*c**3-3*d*a*b*c,p);return [1,w,w*w%p].indexOf(pow(n,(p-1)/3,p));});
if(color.includes(-1))throw Error("norm");
const n=[0,0,0];pts.forEach(([a,b,c],i)=>{if(c===0)n[color[i]]++});
const pen=pts.map(()=>[0,0,0]);
for(const [a,b,c] of pts){
const line=[],N=[0,0,0];pts.forEach(([x,y,z],i)=>{if((a*x+b*y+c*z)%p===0){line.push(i);N[color[i]]++}});
const js=[0,1,2].filter(j=>N.every((v,i)=>v===n[(i-j+3)%3]));
if(js.length!==1)throw Error("line class");
for(const i of line)pen[i][js[0]]++;
}
for(let i=0;i<pts.length;i++)if(!pen[i].every((v,j)=>v===n[(color[i]-j+3)%3]))throw Error("pencil");
out.push({p,n,centers:pts.length});
}
return out;
};
console.log(pencilReplay());
```
