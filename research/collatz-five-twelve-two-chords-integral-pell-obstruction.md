# The first common square-chord addresses have no integer pair of roots

In the [first-thirteen Collatz overlap calculation](https://github.com/eliottcassidy2000/math/blob/146ded5547f82be7a204455fbf3ceac952186b08/research/fermat-collatz-first-thirteen-sharp-65-shared-cylinder-two-chords.md), the two possible common seed addresses at reverse length 65 require both the step-5 and step-12 chords to be squares. On their forward word, eliminating the seed gives
```
10657 a² − 14464 b² = −18831.
```
**This has no positive integer solutions, even before imposing either marked progression.** In particular neither locally viable ternary overlap gives an actual two-chord overlap through 65. This does not rule out either single chord or every more distant join, and does not contradict the local square tests.

## Continued-fraction certificate

Put X=10657a, Y=8b, D=2408482, and M=200681967. The needed equation is X²−D Y²=−M. In fact there are no positive integer X,Y solving this more generous equation. The integer M=3·6277·10657 is squarefree, so gcd(X,Y)=1. If a prime of M divided Y it would also divide X, hence gcd(Y,M)=1. Thus z≡−X/Y mod M is a square root of D mod M. The four possibilities are exactly 33100642, 100687336, 99994631, 167581325 (enumerate square roots at the three primes and combine).

The reduced fraction ((X+zY)/M)/Y approximates α=(z+√D)/M with error
```
|X−√D Y|/(M Y) = 1/[Y(X+√D Y)] < 1/(2Y²).
```
Here X,Y are positive and √D>2, and the fraction is reduced because a common factor of its numerator and Y would divide X. By the continued-fraction approximation criterion it is a convergent of α. This approximation is to the *marked* quadratic irrational, not just to √D.

Start the complete quotients at (P₀,Q₀)=(z,M). Write α_i=(P_i+√D)/Q_i, take its floor k_i, and update P_{i+1}=k_i Q_i−P_i, Q_{i+1}=(D−P_{i+1}²)/Q_i. If c_i/d_i is convergent i (starting at 0), its transformed norm is
```
(Mc_i−zd_i)²−D d_i² = (−1)^(i+1) M Q_{i+1}.
```
Indeed, with E_i=c_i−αd_i, one has E_i/E_{i−1}=−1/α_{i+1}, starting with E_{−1}=1; the norm of α_{i+1} is −Q_i/Q_{i+1}, and the product telescopes. A solution therefore needs |Q_{i+1}|=1. But the full preperiod and first cycle, which suffice because the update is deterministic, give:

| z | Preperiod | Cycle length | Minimum absolute denominator |
| ---: | ---: | ---: | ---: |
| 33100642 | 4 | 67 | 2 |
| 100687336 | 6 | 77 | 9 |
| 99994631 | 3 | 77 | 9 |
| 167581325 | 6 | 67 | 2 |

No norm orbit survives. The local-to-global failure is an integral one (integer roots and integer seed), not a claim that the rational conic violates the Hasse principle. The [joint-square address card](https://github.com/eliottcassidy2000/abstract-structures/blob/ad3f0c55ae9628cbc030bdc17924158ca929024a/abstract-concepts/landing-cylinder-overlap-and-joint-square-conic.md) separates the two kinds of test: keep a single seed when intersecting the reverse cylinders, then require one integral norm solution rather than different local roots at different primes.

```js
const D=2408482n,M=200681967n,H=1551n;
const abs=x=>x<0n?-x:x,mod=(a,b)=>(a%b+b)%b;
function fl(a,b){return b<0n?fl(-a,-b):(a-mod(a,b))/b;}
const prime=p=>{for(let q=2n;q*q<=p;q++)if(p%q===0n)return false;return p>1n;};
const P=[3n,6277n,10657n];
if(!P.every(prime)||P.reduce((x,y)=>x*y,1n)!==M||D!==2n*113n*10657n||H*H>=D||(H+1n)**2n<=D)throw Error("norm data");
let R=[0n],m=1n;
for(let p of P){
 let S=[];for(let z=0n;z<p;z++)if(mod(z*z-D,p)===0n)S.push(z);
 let t=0n;while(m*t%p!==1n)t++;
 R=R.flatMap(x=>S.map(z=>x+m*mod((z-x)*t,p)));m*=p;
}
const out=[];
for(let z of R){
 let P=z,Q=M,seen=new Map(),i=0,small=M;
 let A=0n,a=1n,B=1n,b=0n;
 for(;;){
   let key=P+":"+Q;
   if(seen.has(key)){out.push([String(z),seen.get(key),i-seen.get(key),String(small)]);break;}
   seen.set(key,i++);
   const k=fl(P+H+(Q<0n?1n:0n),Q);
   [A,a]=[a,k*a+A];[B,b]=[b,k*b+B];
   P=k*Q-P;
   if((D-P*P)%Q)throw Error("nonintegral step");
   Q=(D-P*P)/Q; if(!Q)throw Error("rational");
   if(abs(Q)<small)small=abs(Q);
   const X=M*a-z*b;
   if(X*X-D*b*b!==(i%2?-1n:1n)*M*Q)throw Error("norm identity");
 }
}
if(JSON.stringify(out)!=='[["33100642",4,67,"2"],["100687336",6,77,"9"],["99994631",3,77,"9"],["167581325",6,67,"2"]]')throw Error("cycle");
console.log(out);
```
