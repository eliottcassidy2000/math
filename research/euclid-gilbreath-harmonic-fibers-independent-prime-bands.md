# An exact independent-prime component in the Gilbreath multiplicity law

Fix the old ancestry through 80,420,113 and target height **2≤h≤53** at the even apex. Restrict to the compatible parity of the synthetic final half-gap. [Gauss's eventual reverse-fiber count](https://github.com/eliottcassidy2000/math/blob/73e7991dedabb8731ebecc3c27fe54c8927d9057/research/gauss-gilbreath-higher-apex-multiplicity-harmonic-law.md) has two marked residues modulo j after rescaling that parity to the integers, for j=1,…,m=2,346,260. A single band may contribute either one or two witnesses, depending on whether its two residues coincide.

There is an offset-free independent component of this count. Let P be the primes m/2<p≤m, and remove their moduli from the lcm: let L₀=lcm({1,…,m}∖P). **After fixing any residue mod L₀**, the remaining count is a constant plus a sum of 81,640 independent Bernoulli bits with success probabilities 2/p for p∈P, when residues are uniform over the compatible period. Each conditional count realizes **every** integer from the constant through the constant plus 81,640. This is a statement about counts of positive penultimate half-gaps for sufficiently large final half-gaps, and makes no primality assertion about either appended endpoint.

Indeed p>m/2 means it divides no other modulus in the sum and occurs only to the first power in the lcm. All remaining residues modulo these primes are independent of each other and of the fixed small register by CRT. The two residues differ by R_p after rescaling parity, where R_p=h+Σ_{i≥2p, i even}B_i. Since that tail is binary, 0<R_p≤h+m−p<p whenever h≤53: the smallest p is 1,173,157, which gives 2p−m=54. Thus each prime offers exactly two winning classes and at least one losing class, and any combination is independently attainable.

For this prime component the mean is about **0.09674646**, and the probability of zero is about **0.90778608**. It is within **1.20×10⁻⁷** in total variation of a Poisson random variable of that mean. For an elementary bound, a Bernoulli(p) and Poisson(p) have total variation p(1−exp(−p))≤p²; couple independently and sum the failures. This approximation is for the independent component, not the whole reverse-fiber count. In particular it coexists with exact attainable deviations of more than 80,000 at a fixed value of the remaining register.

## Sieve and numerical summary
```js
const m=2346260,P=new Uint8Array(m+1).fill(1);P[0]=P[1]=0;
for(let p=2;p*p<=m;p++)if(P[p])for(let j=p*p;j<=m;j+=p)P[j]=0;
let count=0,first=0,mean=0,varBound=0,logZero=0;
for(let p=m/2+1;p<=m;p++)if(P[p]){
 if(!first)first=p;
 count++;const b=2/p;mean+=b;varBound+=b*b;logZero+=Math.log1p(-b);
}
if(count!==81640||first!==1173157)throw Error("prime register");
console.log({count,first,mean,errorBound:varBound,probZero:Math.exp(logZero)});
```
