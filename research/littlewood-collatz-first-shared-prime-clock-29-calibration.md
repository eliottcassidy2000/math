# Prime 29 is the first possible genuinely joint small-prime clock on a fixed base cylinder

This calibrates the shared-exponent test used on landings 4 and 5. Fix a **single compatible base cylinder** e=e₀ mod M, where 72 divides M and 7 does not divide M. This is the relevant shape once the small dyadic and ternary branches have been fixed. For odd ordinary primes up through 23, if every prime square flag passes on some exponent in this same cylinder, then all those flags pass simultaneously on one exponent. At prime **29** this statement first fails. This is an optimality result for the read architecture, not a claim that the first actual tape needing a joint veto is killed at 29.

## Why none of the smaller clocks can collide

The first periods of the Pell unit up to sign, for primes 5,7,11,13,17,19,23,29, are (2,4,3,7,9,9,11,14). The square v_e² therefore has these as periods; it is not necessary to assume minimality of every square period. For any two primes below 29 the gcd of the listed periods divides 72. Pick an individually passing local phase at each prime, always in the projection of the *fixed* cylinder. Any two choices then agree on their gcd, because that gcd divides M. Generalized CRT glues all choices. This is the shared-state step from the [Gilbreath top-cone sieve](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md) and the [Collatz shared-digit tree](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md), here used to prove a limitation rather than to reject a tape. Do not project off the base cylinder before applying this argument: [the actual 5/97 veto](https://github.com/eliottcassidy2000/math/blob/d1a762132f1696a922355a1e8f7db061e2de3fd1/research/collatz-length67-common-exponent-veto-at-5-and-97.md) can distinguish *different* dyadic branches.

## A calibration read in the same affine-in-seed coordinates

On the actual fixed-pair Pell parametrization B=(8Jv_e²+K)/P, set the artificial square read to
`F(B)=3586646910(PB−K)+5165457991`.
It is 1 modulo every prime at or below 29 except 13 and 29. At 13 it reads v_e²+5, permitting e≡5 or 6 mod 7. At 29 it reads v_e²+2, permitting e≡1 or 2 mod 7 on **either** of the fixed-pair branches e≡0 or 5 mod 8. These masks have nonempty individual compatible lifts into each base cylinder and empty intersection. The coefficient values were made by CRT; they are not asserted to come from any inverse tape. In particular this is different from the [actual length-73 tape with a 13/41 conflict](https://github.com/eliottcassidy2000/math/blob/aabe4b8146771e85bfee552a9cfdf56880f2b424/research/collatz-landing-four-length73-mod-seven-shared-exponent-veto.md).

The single-prime compatibility remains genuine on the unmarked subfamily: for a physical fixed-rung cylinder carrying only the pinned dyadic, integrality and ternary digits, neither the added period 7 nor 14 contains the factors required by the [exact no-seam projection](https://github.com/eliottcassidy2000/math/blob/c4b920ebffafd1629695c886d12760f4962db187/research/collatz-no-seam-projection-and-first-complete-fibers.md). Each local read therefore has an unmarked lift, and the joint contradiction never assumes a seam.

## Exact replay

```js

const primes=[5,7,11,13,17,19,23,29], P=14755320499n,J=3n**20n,K=92064214136n;
const a=3586646910n,b=5165457991n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function clock(p){
 let u=1,v=1,A=[];
 do{A.push(v*v%p);[u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];}
 while(!(u===1&&v===1)&&!(u===p-1&&v===p-1));
 return A;
}
const T=primes.map(clock);if(String(T.map(x=>x.length))!=='2,4,3,7,9,9,11,14')throw Error('periods');
for(let i=0;i<7;i++)for(let j=0;j<i;j++)if(72%gcd(T[i].length,T[j].length))throw Error('shared residual digit');
for(const p of [2,3,5,7,11,17,19,23])if(a%BigInt(p)||b%BigInt(p)!==1n)throw Error('invisible prime');
for(const p of [13,29]){
 const q=BigInt(p);if(a*8n*J%q!==1n||b%q!==(p===13?5n:2n))throw Error('CRT coefficients');
 const C=clock(p),Q=new Set(Array.from({length:p},(_,i)=>i*i%p));
 for(const branch of [0,5]){
  const d=gcd(C.length,8),S=[...new Set(C.flatMap((v,e)=>(e-branch)%d===0&&Q.has((v+Number(b%q))%p)?[e%7]:[]))].sort();
  if(String(S)!==(p===13?'5,6':'1,2'))throw Error([p,branch,S]);
 }
}
if(gcd(Number((P-1n)%7n),7)!==1)throw Error('base modulus');
console.log('first unpinned shared clock: 13 and 29; both branches individually nonempty, jointly empty');

```
