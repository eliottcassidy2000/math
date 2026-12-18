# Optimizing the binary plateau phase lowers the forced prime-wheel cost

The [binary-site plateau construction](https://github.com/eliottcassidy2000/abstract-structures/blob/9d12c24070e4871a2ddaf1f9ad8a4d94b002af45/abstract-concepts/gilbreath-all-depth-binary-site-plateaus-prime-wheel.md) says that any binary site word satisfying (E−1)^k S=1 gives an integer plateau of height c at depth d=k−1≥2. Here E is the forward shift, arithmetic in this recurrence is over F₂, and the half-gaps are A+c(S_(i+1)−S_i). There are 2^k such marked words, all with period P the least power of two strictly above k. Choosing the standard binomial word gives the [forced-prime coefficient 1/2 at every even depth](https://github.com/eliottcassidy2000/abstract-structures/blob/4c4de68f4967111587eca54fcbaac3b2b848872d/abstract-concepts/gilbreath-binary-site-prime-wheel-exact-height-divisor.md). That coefficient is not inherent in an even-depth plateau.

For a fixed word S define R_b(a) as its longest cyclic run of symbol b along odd step a modulo P. The cited first-hit calculation gives the forced-prime asymptotic log M_N=κ(S)N+o(N), where
```
κ(S)= (2/P) sum_(a odd mod P) 1/(1+min(R_0(a),R_1(a))).
```
The asymptotic is for fixed depth and a fixed positive height c, as the number N of sites grows. M_N is the product of primes forced to divide A, not the least admissible A.

**Result.** For every sufficiently large depth there is a phase word with both run lengths at least
```
l = floor(log2 k − 2 log2(log2 k) − 2)
```
in **every** odd step. Thus the optimal κ is at most 1/(1+l), which is (1+o(1))/log₂ k as a bound in depth. Even at depth 4 the optimum is 1/3 instead of 1/2.

## Why all steps can work simultaneously

Choose a uniformly random solution via its first k bits. Let a be odd. Reading S along step a is a permutation of the marked solutions: on period-P words, the operator E^a−1 is (E−1)(1+E+...+E^(a−1)). The second factor acts on the constant word as multiplication by a=1 in characteristic two. Hence decimation preserves the equation (E−1)^k S=1, and its inverse decimation exists because a is invertible modulo P. The first k bits of every decimated word are therefore independent fair bits.

Divide those k bits into floor(k/l) disjoint blocks of size l. For one prescribed symbol and step the probability of seeing no monochromatic block of that symbol is (1−2^(-l))^floor(k/l). There are P/2 steps and two symbols, so whenever
```
P (1−2^(−l))^floor(k/l) < 1
```
a solution exists. With L=log₂ k and the displayed l one has 2^(-l)≥4L²/k, l≤L, and P≤2k. The failure bound is at most 2k exp(−4L+o(1)), which tends to zero. No independence across different steps is claimed or used.

## Exact finite optima

These count initial-bit words, not translation classes. The scan multiplies each summand by a common integer denominator before comparing, so ties are exact.

| Fold depth d | Period P | Minimum κ | Optimal marked words | Example word |
|---:|---:|---:|---:|:---|
| 2 | 4 | 1/2 | 8 | 0001 |
| 3 | 8 | 4/15 | 16 | 00001111 |
| 4 | 8 | 1/3 | 16 | 11000110 |
| 5 | 8 | 7/24 | 32 | 10100011 |
| 6 | 8 | 1/3 | 64 | 10100001 |
| 7 | 16 | 13/60 | 128 | 0010000011011111 |
| 8 | 16 | 9/40 | 128 | 1101000001111010 |
| 9 | 16 | 9/40 | 128 | 0101100000111110 |
| 10 | 16 | 1/5 | 64 | 0101101000011110 |
| 11 | 16 | 9/40 | 128 | 1101100100001011 |
| 12 | 16 | 19/80 | 512 | 1011100100000111 |
| 13 | 16 | 17/80 | 128 | 1101001101000011 |
| 14 | 16 | 1/5 | 64 | 1110010010100001 |

Replay:
```js
for(let k=3;k<=15;k++){
 let P=2;while(P<=k)P*=2;
 const J=Array.from({length:k},(_,i)=>i).filter(i=>(i&k)===i);
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const Q=Array.from({length:P/2+1},(_,i)=>i+1).reduce((x,y)=>x*y/gcd(x,y),1);
 let best=Infinity,count=0, example;
 for(let m=0;m<2**k;m++){
  const s=Array.from({length:k},(_,i)=>(m>>i)&1);
  for(let i=0;i+k<P;i++)s.push(J.reduce((a,j)=>a^s[i+j],1));
  let total=0;
  for(let step=1;step<P;step+=2){
   let longest=[0,0],h=0,last=-1;
   for(let j=0;j<2*P;j++){
    const b=s[(j*step)%P];h=b===last?h+1:1;last=b;
    longest[b]=Math.max(longest[b],h);
   }
   total+=Q/(1+Math.min(...longest));
  }
  if(total<best){best=total;count=1;example=s.join("");}
  else if(total===best)count++;
 }
 const den=Q*P/2,g=gcd(best,den);
 console.log(k-1,P,best/g,den/g,count,example);
}
```

The [earlier monotone Lucas-wheel chamber](https://github.com/eliottcassidy2000/math/blob/9f3e7f3071f512338295e2401ee5ee7ab85709e7/research/gilbreath-positive-depth-plateaus-leading-lucas-wheel.md) has a different palette of prime obstructions because its integer difference signs are fixed. Here their freedom permits an entire affine space of site words; odd decimation preserves the eventual plateau but changes the prime-wheel run marks. This gives a strict improvement to the *forced divisor*, not an upper bound for the least positive shift, and not an assertion about actual consecutive primes or the Gilbreath leading wall.
