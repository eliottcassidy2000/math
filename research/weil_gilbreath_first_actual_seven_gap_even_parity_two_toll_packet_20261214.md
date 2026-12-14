# The width-seven even-parity cheap rib packet occurs on actual consecutive primes

The [odd bilateral obstruction](https://github.com/eliottcassidy2000/math/blob/6b4966255b898543b8c76a54cd74604f793f8312/research/gilbreath_odd_bilateral_one_hot_two_prime_obstruction_20261214.md) requires **odd total divided parity**. Without that hypothesis, the seminar's surviving length-seven word (1,1,1,2,1,1,1) was locally admissible at m=3. Here is its first actual consecutive-prime occurrence:

    97773407 |
    97773421, 97773427, 97773433, 97773439,
    97773451, 97773457, 97773463, 97773469 |
    97773491

The bars mark the nearest exterior primes. The eight named run primes are 1 modulo 6 and both exterior primes are 5 modulo 6, so the run is maximal. The increments are 6(1,1,1,2,1,1,1), with normalized sum 8 (even). Both divided driver schedules are (1,0,0,1,0,0,0), giving a paired standing toll (2m,2m). This is one unconditional witness, not a claim of infinitely many packets or of a wall path through them.

## Minimality and consecutive verification

There are four prime tuples with requested offsets (0,6,12,18,30,36,42,48) up through this first consecutive occurrence. The earlier first primes and their additional prime offsets strictly between the ends are:

| First prime | Extra prime offsets |
|---:|---|
| 11 | 2,8,20,26,32 |
| 26681 | 2,20,32 |
| 9606251 | 2 |
| 97773421 | none |

The first search used a wheel of product 9699690 with 2970 admitted starts per period, then trial division. Minimality was cross-checked by the independent odd-only Eratosthenes replay below. The outside interval was also checked by trial division through each candidate's square root. This is a different local class than the [depth-one bounded-wheel packets](https://github.com/eliottcassidy2000/math/blob/3acbecd137bc4265c7f77d444d23756ed98f94c2/research/weil_gilbreath_bounded_depth_one_joint_prime_wheel_cutoffs_20261214.md): here the shared additional toll is at depth three.

```js
const N=97773491,A=new Uint8Array((N>>1)+1);
A[0]=1;
for(let p=3;p*p<=N;p+=2) if(!A[p>>1])
 for(let n=p*p;n<=N;n+=2*p) A[n>>1]=1;
const O=[0,6,12,18,30,36,42,48];
const E=Array.from({length:24},(_,i)=>2+2*i).filter(a=>!O.includes(a));
const primes=[];
for(let p=97773407;p<=N;p+=2)if(!A[p>>1])primes.push(p);
if(String(primes)!=="97773407,97773421,97773427,97773433,97773439,97773451,97773457,97773463,97773469,97773491")throw Error("nearest primes");
let first=null,tuples=[];
for(let s=3;s+48<=N;s+=2)if(O.every(o=>!A[(s+o)>>1])){
 const extras=E.filter(x=>!A[(s+x)>>1]);
 tuples.push([s,extras]);
 if(!extras.length){first=s;break;}
}
if(first!==97773421||tuples.length!==4)throw Error("minimum");
let row=O.slice(1).map((v,j)=>(v-O[j])/6),L=[],R=[];
while(row.length){L.push(row[0]); R.push(row.at(-1));row=row.slice(1).map((v,j)=>Math.abs(v-row[j]));}
if(String(L)!=="1,0,0,1,0,0,0"||String(R)!==String(L))throw Error("tolls");
console.log({primes,tuples,L,R});
```
