# No 75-prime gap-ten run can start below 10^27

**Finite-exact.** The [six 75-site extremizers for ordinary gap cap ten](https://github.com/eliottcassidy2000/math/commit/8af715fc84b770d9d6c381744ec6458fc7ee5b87) require no additional composite guards. If all 75 named sites are prime and the start is above 37, every omitted interior site is automatically composite. Nevertheless none of the six patterns can have prime sites at a start below 10^27. The proof is pure residue elimination through 167, not a scan of primes to that height.

## Consecutiveness is automatic at the extremum

For a normalized retained template V and each p≤37, the set of a mod p such that a+V contains no zero has size one. This exact check holds for all six templates. Combine these starts modulo
    M=37#=7,420,738,134,810.

For p≤31 the unique start is that of the appropriate 76-slot wheel parent. Between its marked endpoints the parent consists of every residue simultaneously allowed by p≤31: a wheel component cannot omit a reduced residue between two of its sites. Any interior point not in it is therefore forced composite. Inside the parent only the one deleted site remains, and the unique phase mod 37 forces that site divisible by 37. The endpoints are unchanged in every deletion. Thus beyond 37, being an occurrence of one of these prime tuples is *equivalent* to being a 75-prime run with full gaps at most ten. No extra covering primes are necessary. The previously certified 75 ceiling means any such occurrence is maximal. Dickson remains a sufficient condition for actual occurrences, not an unconditional existence statement.

## Elimination

The starts in the table are normalized to [0,M−1]. Only starts a+kM with k≥0 need consideration. For q>37 let B_q be the set of k modulo q for which a+Mk+V avoids zero. CRT over q=41 through 73, truncating to the exact upper bound k≤floor((10^27−1−a)/M), leaves the listed counts. On this range the combined new period already exceeds the upper bound for k. Directly filtering those finite k through successive primes empties every list no later than 167.

| Deleted parent offset | a mod M | k after through 73 | First empty prime |
|---:|---:|---:|---:|
| 24 | 425173941583 | 641269 | 137 |
| 212 | 778188998747 | 840597 | 149 |
| 238 | 6642549135613 | 840255 | 149 |
| 210 | 2430778842883 | 930861 | 149 |
| 240 | 4989959291477 | 931493 | 167 |
| 426 | 6995564192777 | 641434 | 163 |

Every eliminated site is greater than every filtering prime: the smallest possible a already exceeds 4·10^11. Starts at or below 37 were ruled out by the initial 30-prime run and its terminating gap in the cited ceiling proof. Hence no issue arises from a site equal to its trial divisor.

## Replay (append to the previous certificate)

Here V is the six-element array from the cited wheel recursion, retaining its order or otherwise comparing by a as below. The bound uses BigInt for starts and integer-safe JS numbers for k and the prefix CRT period (the last period multiplied is 5,488,629,279,099,587 < 2^53). The arrays stay sorted because residue classes are expanded in increasing blocks of the old period, and filtering retains order.

```js
const small = [2,3,5,7,11,13,17,19,23,29,31,37];
const isPrime = p => {
  for(let q=2;q*q<=p;q++) if(p%q===0) return false;
  return p>=2;
};
const qs=Array.from({length:127},(_,i)=>41+i).filter(isPrime);
const expected = new Map([
 ["425173941583",[641269,137]], ["778188998747",[840597,149]],
 ["6642549135613",[840255,149]], ["2430778842883",[930861,149]],
 ["4989959291477",[931493,167]], ["6995564192777",[641434,163]]
]);
for(const v of V){
  let a=0n,M=1n;
  const named = small.map(p=>{
    const ok=Array.from({length:p},(_,x)=>x).filter(x=>v.every(s=>(x+s)%p));
    if(ok.length!==1) throw Error("non-singleton");
    const pp=BigInt(p);
    while(a%pp!==BigInt(ok[0])) a+=M;
    M*=pp;
    return ok[0];
  });
  if(M!==7420738134810n || !expected.has(String(a))) throw Error("CRT");
  for(let x=1;x<v.at(-1);x++)
    if(!v.includes(x)&&!small.some((p,j)=>(named[j]+x)%p===0))
      throw Error("missed omitted site");
  const K=Number((10n**27n-1n-a)/M);
  if(!Number.isSafeInteger(K)) throw Error("unsafe bound");
  let period=1,R=[0],after73,empty;
  for(const q of qs){
    const step=Number(M%BigInt(q)),anchor=Number(a%BigInt(q));
    const occ=new Set(v.map(x=>x%q));
    const ok=Array.from({length:q},(_,k)=>!occ.has((q-(anchor+k*step)%q)%q));
    if(period<=K){
      const S=[];
      for(let j=0;j<q&&j*period<=K;j++){
        const y=j*period;
        for(const x of R){if(x+y>K)break;if(ok[(x+y)%q])S.push(x+y);}
      }
      R=S;period*=q;
      if(!Number.isSafeInteger(period))throw Error("unsafe period");
    } else R=R.filter(k=>ok[k%q]);
    if(q===73)after73=R.length;
    if(!R.length){empty=q;break;}
  }
  const [count,last]=expected.get(String(a));
  if(after73!==count||empty!==last)throw Error("elimination");
  expected.delete(String(a));
}
if(expected.size)throw Error("missing template");
```

The proof does not change the global 75 upper bound or the certified 30 lower bound. It narrows what a realization proof must show: a prime-tuple occurrence in six explicit, sparse arithmetic progressions, with consecutiveness already forced.
