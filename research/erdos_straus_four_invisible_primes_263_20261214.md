# Exactly four squarefree cofactor primes can hide at residual 263

Continue the [invisible two-prime split calculation](https://github.com/eliottcassidy2000/math/commit/dff072d2576459bb47d05b923821bbaae1dc905a). Fix the same hard 131→263 minus phase, with X=786U and exact forced valuations, U>1 coprime to 786. Use logarithms to the base 2 in the quotient of the units by ±1. This quotient has prime order 131 and 2 is nonidentity, hence a generator. Then log(2)=1, log(3)=83, and log(131)=−1. As the P coordinate supplies either sign, the set of detectable cofactor logs is
    S={0,±1,±2,±46,±47,±48,±49,±50}.
The cofactor log is 46. Equality with the grouped minimum of three holds exactly when every actual centered cofactor ratio outside {1,U,1/U} has log outside S.

The key upper bound uses the same differences twice, not an assumed independent uniform distribution. The six-element set K={0,1,2,48,49,50} has K−K contained in S. Take the logs of all actual divisors of U except U itself. These logs must be distinct and no difference of distinct logs is in S: any such difference would come from a physical ratio, and the only allowed extremal pair of divisors {1,U} was broken by deletion. Hence the translates of K by these logs are disjoint in the 131-slot group. It follows that 6(τ(U)−1)≤131 and τ(U)≤22. In particular a squarefree U can have at most four prime factors.

This is sharp for squarefree U. Four prime logs (3,6,12,25) sum to 46, and enumeration on {-1,0,1}⁴ gives exactly the constant words −1,0,+1 as hits to S. One realization is
    P = 607852773475355521
    X_131 = 3·50654397789612971
    X_263 = 786·271·199·151·23741959.
All the displayed factors apart from 786, and P, are prime (deterministic 64-bit strong probable-prime test below). The paired full counts are (1,3). This gives the exact answer four on this squarefree valuation stratum, not a bound of four on the prime multiplicities of a general nonsquarefree U.

```js
function prime(n){
 if(n<2n)return false;
 for(const q of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){
   if(n===q)return true;if(n%q===0n)return false;
 }
 let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++}
 for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){
   a%=n;if(!a)continue;let x=1n;
   for(let e=d;e;e>>=1n,a=a*a%n)if(e&1n)x=x*a%n;
   if(x===1n||x===n-1n)continue;
   let ok=false;for(let j=1;j<s;j++){x=x*x%n;if(x===n-1n){ok=true;break}}
   if(!ok)return false;
 }
 return true;
}
const p=607852773475355521n;
if(p%840n!==1n||p%131n!==130n||p%263n!==262n||!prime(p))throw Error('input');
for(const [m,f,w] of [[131n,[3n,50654397789612971n],1],[263n,[2n,3n,131n,271n,199n,151n,23741959n],3]]){
 let X=(p+m)/4n,N=p*X,D=[1n];
 if(!f.every(prime)||X!==f.reduce((a,b)=>a*b,1n))throw Error('factorization');
 for(const q of [p,...f])D=D.flatMap(t=>[t,t*q,t*q*q]);
 if(D.filter(t=>t<N&&(t+N)%m===0n).length!==w)throw Error('count');
}
```
