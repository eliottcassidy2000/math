# How often the all-panels unit pairing guarantee fails

[Gauss's odd registered seam analysis](https://github.com/eliottcassidy2000/math/commit/7c4eb8bea7da84e0e77fa4a4bacb9b0d11913948) gives a necessary and sufficient criterion for the **all-panels pairing guarantee in fixed width**: for n=2k+1 it holds exactly when φ(n)−1≥k. This is a statement about arbitrary marked hit panels in the unit-difference clock, not about all possible labelings or the actual optimal layer number of a support graph.

The exceptional odd widths have relative natural density **strictly between 2.173% and 2.376%**. The only exceptions having at most three distinct prime factors have prime supports {3,5,7}, {3,5,11}, or {3,5,13}. This classifies all prime powers of those three width templates, not only the first trap at 105.

## Arithmetic reduction

Since n is odd, failure is equivalent to φ(n)/n<1/2 (equality is impossible). Euler's product depends only on prime support. Two primes cannot fail since (1−1/3)(1−1/5)=8/15>1/2. With three, any support not containing both 3 and 5 has product at least (1−1/3)(1−1/7)(1−1/11)>1/2. With both 3 and 5, writing q for the third prime gives a failure exactly when q<16.

For natural density, use the classical distribution theorem of Schoenberg, as recalled in [Erdős's primary paper on the density of totient-ratio sets](https://www.renyi.hu/~p_erdos/1938-09.pdf). All even n have ratio ≤1/2, so subtract their density 1/2 and normalize among the odd integers. Equivalently the odd limiting law is the product of (1−1/p)^B_p over odd primes with independent B_p of success probability 1/p. The finite prime conditions follow by CRT and the product tails converge in mean using Σ 1/p². Conditioning on odd integers does not introduce an atom at 1/2: the full weak limit is a mixture with the odd law with positive weight and is atomless.

## Certified bracket, not a finite-width frequency estimate

Enumerate all odd prime-occupancy patterns up to 73 (20 primes), weighting by their exact CRT mass. If the partial product R is below 1/2, this entire event fails, yielding the lower bound. Otherwise failure requires Y=Σ_(p>73) B_p/p > 1−1/(2R), since the product of the remaining factors is at least 1−Y.

For the upper bound, each coefficient of E exp(tY) is at most the corresponding coefficient of exp(Σ_j A_j t^j/j!), with A_j=Σ_(p>73) p^(−j−1): expand the Bernoulli factors and bound each (1+u) by exp(u) coefficientwise. Bound the first five A_j by an exact prime sieve through 100,000 and the integral tail 1/(j·100000^j); then the exponential-series recurrence bounds the first five moments. For each surviving prefix, take the minimum of 1 and the five Markov bounds E Y^j / gap^j. BigInt floor/ceiling arithmetic certifies the interval stated above.

## Archive ledger

- [November lacunary-prime totient spikes](https://github.com/eliottcassidy2000/math/commit/a7d29b4188c5c83bde6a380fef4c0a09439d99ce): distinguish what finite prime occupancy proves from what the tail can change. Here the tail has a uniform probability bound; no claim about the atypical constructed kernels transfers.
- [March CRT base-42 Erdős–Straus search](https://github.com/eliottcassidy2000/math/commit/5aa765325308b3c7d286f775df12cdcf21f9f6ec): keep small-prime fibers exact before addressing a global residue conclusion. Its decomposition certificates are different from the density estimate.
- [July Lonely Runner rational-witness sieve](https://github.com/eliottcassidy2000/math/commit/925bd01c4a9a7be2eb0821588458bfa7becd12ac): separate the bounded denominator gate from the unbounded problem. Here large primes truly admit a summable tail; the archived bounded-dispatch observation is not an unbounded Lonely Runner proof.

```js
const P=73,T=100000,S=10n**36n,I=new Uint8Array(T+1).fill(1);I[0]=I[1]=0;
for(let p=2;p*p<=T;p++)if(I[p])for(let q=p*p;q<=T;q+=p)I[q]=0;
const B=[];for(let p=3;p<=P;p++)if(I[p])B.push(BigInt(p));
const up=(a,b)=>(a+b-1n)/b, A=[0n],M=[S];
const C=(n,k)=>k?C(n-1,k-1)*BigInt(n)/BigInt(k):1n;
for(let j=1;j<=5;j++){let a=up(S,BigInt(j)*BigInt(T)**BigInt(j));for(let p=P+1;p<=T;p++)if(I[p])a+=up(S,BigInt(p)**BigInt(j+1));A.push(a);let z=0n;for(let k=1;k<=j;k++)z+=C(j-1,k-1)*A[k]*M[j-k];M.push(up(z,S));}
const rest=[1n];for(const p of [...B].reverse())rest.unshift(p*rest[0]);
let L=0n,U=0n;
function visit(i,a,b,w){
 if(2n*a<b){const v=w*rest[i];L+=v;U+=v*S;return;}
 if(i===B.length){
   const g=2n*a-b,h=2n*a;let z=S;
   for(let j=1;j<=5;j++){const t=up(M[j]*h**BigInt(j),g**BigInt(j));if(t<z)z=t;}
   U+=w*z;return;
 }
 const p=B[i];visit(i+1,a,b,w*(p-1n));visit(i+1,a*(p-1n),b*p,w);
}
visit(0,1n,1n,1n);
if(L*100000n<=2173n*rest[0]||U*100000n>=2376n*rest[0]*S)throw Error("bounds");
console.log([L.toString(),U.toString(),rest[0].toString(),M.map(String)]);
```
