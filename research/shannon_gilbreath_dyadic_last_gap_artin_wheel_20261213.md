# An Artin sieve for the last gap of a fastest Gilbreath reset

Combine [Fermat's prime reset](https://github.com/eliottcassidy2000/math/commit/783d3bf55d4f2e32a23e9fee1967b82b3d0c6542), [Hardy's span theorem](https://github.com/eliottcassidy2000/math/commit/8b0bd7d0ea967b200395139f3e3346f298d8c52a), and [the append wheel](https://github.com/eliottcassidy2000/math/commit/a81385fe24833f9b8a073fc3d09ce92c7884b452).

Fix k>=2 and Q=2^k. Keep the first k-1 half-gaps 2^(k-1),...,2 and let the last half-gap be d. The row gives the same shortest k-fold reset on [0,Q] iff d is positive odd and d<=2k-1. It is then prime-tuple admissible iff no odd prime q dividing d-2 satisfies q-1<=k and ord_q(2)=q-1.

**Geometry.** The right-edge value of every nonempty derived row of the fixed prefix is 2. The appended right edge undergoes x -> |x-2| at each of k-1 steps; the earlier driver values are unchanged. The last equals 1 iff d is positive odd and d<=2k-1. This is the unique optimal schedule at cap Q.

**Arithmetic.** Subtract 2Q from the offsets relative to the first prime. The prefix occupies -2^(k+1),-2^k,...,-4 (k consecutive powers with a minus sign), and the final offset is 2(d-2). Modulo an odd q, zero is missing from the prefix. Filling the field requires the final offset to add zero and the prefix to occupy all nonzero residues. This gives the claimed criterion; parity poses no obstruction. The third admissible d in this fixed-prefix family is 9 for every k>=5: d=5 and d=7 are vetoed by 3 and 5 respectively, and ord_7(2)=3. For k=5 only 1,3,9 pass.

**A third actual cap-32 packet.** The cases d=1,3,9 have raw spans 62,66,78. The third occurs at consecutive primes

    11649731, 11649763, 11649779, 11649787, 11649791, 11649809
    raw gaps: 32,16,8,4,18
    half-gaps: 16,8,4,2,9
    driver: 16,8,4,2,1.

A sieve through 12,000,000 gave 17 occurrences of the fixed four-gap prefix with a following prime, and this is its first d=9 occurrence.

**Limiting fraction of shapes.** Write P for the odd primes with ord_q(2)=q-1. Among the k geometric choices 1,3,...,2k-1 the admissible fraction tends unconditionally to product_(q in P)(1-1/q), allowing zero. A fixed finite bank has the displayed CRT density. If sum_(q in P)1/q diverges, the finite bank products tend to zero, giving the result by the upper bound. Otherwise the additional wheels q>Y remove at most k*sum_(q>Y,q in P)1/q+O(pi(k+1)) choices, since each removes at most k/q+1. First let k tend to infinity, then Y. [Hooley's conditional Artin density theorem](https://doi.org/10.1515/crll.1967.225.209) implies a zero limit under its GRH hypothesis. This counts admissible shapes, not occurrences or transport to the left wall.

```js
const N=12_000_000,a=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!a[p])for(let j=p*p;j<=N;j+=p)a[j]=1;
const P=[];for(let p=3;p<=N;p+=2)if(!a[p])P.push(p);
const hit={};let prefix=0;
for(let i=0;i+5<P.length;i++){
 if(![32,16,8,4].every((g,j)=>P[i+j+1]-P[i+j]===g))continue;
 prefix++;let d=(P[i+5]-P[i+4])/2;
 if(d%2===1&&d<=9&&!(d in hit))hit[d]=P.slice(i,i+6);
}
console.log({prefix,hit});
```
