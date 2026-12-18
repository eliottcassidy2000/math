# Exact ternary inverse phases for a named square-sum Collatz edge

This extends the [first two ternary digits](https://github.com/eliottcassidy2000/math/blob/b7dc729e65070949a53ba27540ec134248050890/research/littlewood-collatz-square-marks-unconditional-dyadic-crossings.md) to every depth. Unlike a height bound, it is an exact existence test for one prescribed backward word followed by one marked edge, with no size cap on the positive integers. It does not test a cycle or replace the integral Pell test for two simultaneous marks.

## Exact compiler

Write the positive odd accelerated step as x→y=(3x+1)/2^a. At a square mark x+y=t², t is even; and solving the two equations gives
```
D = 2^a+3,  x = (2^a t²−1)/D,  y = (3t²+1)/D.
```
We restrict to a fixed even a≥2, as in the square-exit model; the test below does not require a classification of odd a.

Given a backward word b₁,…,b_r of positive exponents, set B_j=∑_{i≤j}b_i and C_1=1, C_j=2^{b_j}C_(j−1)+3^{j−1}. Its j-th backward site must be (2^{B_j} x−C_j)/3^j. Consequently the complete test on the root t is
```
t² ≡ (2^{B_r}+D C_r) / 2^{a+B_r}  (mod 3^r).
```
This single congruence implies all earlier ones by reduction of the numerator and invertibility of powers of 2. It is sufficient: take t even and t≡2^(−a/2) mod D, independently by CRT, to make x integral; choose t arbitrarily large in any solution class to make every site positive. All the sites are odd, including y because its numerator and D are odd, so the indicated halving exponents are exact. If even one backward site exists, x is a unit mod3. In the fixed even-a setting, x≡t²−1 mod3, so necessarily 3|t, x≡2 mod3, and b₁ is odd.

## Sharp phase count and an arbitrary-depth first veto

Fix a and the whole tail b₂,…,b_r. Then C_r is a unit mod3 and does not depend on b₁. The powers of 2 generate the units modulo 3^r: 2 has order 2 mod3, and v₃(4^(3^j)−1)=1+j by binomial induction. Thus the b₁-classes of period 2·3^(r−1) biject to the possible unit residues of x. Their corresponding values of t² are precisely the residues congruent to 0 or 2 mod3. Only the former can be squares; there are exactly
```
S_r = 1 + ∑_{j=1}^{floor((r−1)/2)} 3^{r−2j−1}
    = (3^(r−1) + (7 if r odd, 5 if r even))/8.
```
Indeed zero counts once, and a nonzero square has even valuation 2j≥2 and a unit part congruent to 1 mod3; every such unit lifts a square by the invertible derivative. These S_r phases are all odd. Among the odd b₁ phases the share tends to **1/8**, uniformly in the fixed backward tail; among all phases it tends to 1/16. This matches the number in the modular multiplication wedge but is not a claim about the density of marks on an actual orbit. Already at r=2 the formula reproduces the forbidden b₁≡a−1 mod6 in the earlier crossing proof.

For every r≥2, choose b₁ whose required t² residue is 2·3^(r−1). It passes at depth r−1 (zero), yet is not a square at depth r, whether by odd valuation or by nonsquare unit. Thus no fixed number of ternary digits can implement all these backward tests. At a=2 and tail all 2, the surviving phases at depth four are 15,33,45,51 modulo 54.

## The two archive numbers as actual reads

For the low-cost mark a=2 the equations read **7x+1=144v²** with t=6v. This is exactly the 144 coefficient on the [aliquot rail matched by Hadamard](https://github.com/eliottcassidy2000/math/blob/ceea8cb51071c801c848da62153343cd4f29e65a/research/collatz-144-1440-sharp-two-halving-square-mark-pell-seams.md), not just a shared numeral. Every admissible backward word gives x≡41 mod144. Lifting to 1440 selects exactly
```
x = 185,329,617,905,1049,1337 (mod 1440).
```
The new binary bit splits x into 9 or 25 mod32, since x=(144v²−1)/7. The independent factor 5 allows x≡0,2,4, with respective relative frequencies 2/5,1/5,2/5 in v. CRT makes all six lifts genuine for **every** admissible word, independently of the ternary test, since the extra v requirements are just mod2 and mod5 and the integrality pin is at 7. Example: b=(3,2) and t=18 give 657→493→185→139. The [historical six-tournament file](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/h63_fast.out#L15-L37) counts 1440 labelings for each of several Hamilton-path counts: that is an independent occurrence, illustrating why an aggregate count and its needed stratum should be kept separate, not a source of the arithmetic.

The mod-5 lift here constrains a **named square source**; this differs from the [near-equidistributed five terminal lifts](https://github.com/eliottcassidy2000/math/blob/1cd10e1aa496a9b4f8d20d9c804c2226163467fe/research/riemann-collatz-144-1440-terminal-mixing.md) in an unmarked transfer. It also differs from the [fifth-split sieve](https://github.com/eliottcassidy2000/math/blob/f59a7549b08467551bab01b099de3c546d04d1f9/research/collatz-fifth-split-144-1440-square-mark-sieve.md), which fixes the landing and varies the marked exponent.

## Replay

Enumerate the square residues modulo 3^r directly and check the phase count on 108 fixed mark/tail choices; independently enumerate actual integral two-predecessor trajectories for the six lifts.

```js
function replay(){
const mod=(x,m)=>(x%m+m)%m;
const pow=(x,n,m)=>{let a=1;for(;n;n>>=1,x=x*x%m)if(n&1)a=a*x%m;return a};
const inv=(x,m)=>pow(x,2*m/3-1,m);
let fixture=[],count=0;
for(let r=1;r<=9;r++){
 const m=3**r,per=2*m/3;
 const sq=new Set(Array.from({length:m},(_,x)=>x*x%m));
 for(const a of [2,4,6,10])for(const tail of [Array(r-1).fill(2),Array(r-1).fill(1),Array.from({length:r-1},(_,i)=>i%5+1)]){
  let c=1,B=0;
  tail.forEach((b,j)=>{c=(pow(2,b,m)*c+3**(j+1))%m;B+=b});
  const d=(pow(2,a,m)+3)%m, hit=[];
  for(let b=1;b<=per;b++){
   let x=pow(2,b+B,m);let target=mod((x+d*c)*inv(x*pow(2,a,m)%m,m),m);
   if(sq.has(target)){if(b%2!==1)throw Error("parity");hit.push(b);}
  }
  if(hit.length!==(3**(r-1)+(r%2?7:5))/8)throw Error("count");
  if(a===2&&tail.every(b=>b===2))fixture.push([r,hit.length,hit.slice(0,4)]);
  count++;
 }
}
const xs=new Set();for(let t=18;t<18+2*7*9*5*32;t+=6){
 if((4*t*t-1)%7)continue;
 let x=(4*t*t-1)/7,y=(3*x+1)/4;
 let z=(8*x-1)/3,w=(4*z-1)/3;
 if(!Number.isInteger(w)||!Number.isInteger(z))continue;
 if(w%2!==1||z%2!==1||x+y!==t*t)throw Error("fixture parity");
 xs.add(x%1440);
}
const read=[...xs].sort((a,b)=>a-b);
if(read.join()!=="185,329,617,905,1049,1337")throw Error("ports");
return {count,fixture,read};
}
console.log(replay())
```
